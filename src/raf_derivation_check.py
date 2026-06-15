# -*- coding: utf-8 -*-
"""raf_derivation_check.py — 2ln2/L 導出機構の数値検証.
閾値c_cでの q_k 分布を取り、(a)フロント(q=0.5)位置≈L, (b)γ_c·L→ln2, (c)A/N≈0.5,
(d)フロントで開裂支持≪連結支持 を確認 → 導出 c_c→2ln2/L を裏付け."""
import sys, math, numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent)); sys.stdout.reconfigure(encoding="utf-8")
import raf_meanfield_cleavage as RV

def profile(L, c, iters=3000):
    n=np.array([2.0**k for k in range(1,L+1)]); Ntot=n.sum(); q=np.ones(L)
    for _ in range(iters):
        A=(n*q).sum(); g=1-np.exp(-c*A/Ntot); qn=q.copy()
        for k in range(3,L+1):
            lig=1.0
            for j in range(1,k): lig*=(1-q[j-1]*q[k-j-1]*g)
            clv=1.0
            for j in range(1,L-k+1): clv*=(1-q[k+j-1]*g)**(2**(j+1))
            qn[k-1]=1-lig*clv
        qn[0]=qn[1]=1.0
        if np.max(np.abs(qn-q))<1e-12: q=qn; break
        q=qn
    A=(n*q).sum()
    return q, g, A/Ntot

print(f"{'L':>4} {'c_c':>9} {'γ_c·L':>8} {'A/N':>6} {'front(q=0.5)':>12} {'ln2':>6}")
for L in [40,80,120]:
    cc=RV.critical_c(L); q,g,AN=profile(L,cc)
    # フロント: q が 0.5 を下回る最小k
    below=np.where(q<0.5)[0]
    front = (below[0]+1) if len(below)>0 else L
    print(f"{L:>4} {cc:>9.5f} {g*L:>8.4f} {AN:>6.3f} {front:>12} {math.log(2):>6.4f}")
# フロント近傍で 連結支持 vs 開裂支持
L=80; cc=RV.critical_c(L); q,g,AN=profile(L,cc)
print(f"\nL={L}, フロント近傍の支持(連結 Σq_jq_(k-j) vs 開裂 Σ2^(j+1)q_(k+j)):")
for k in [L-2,L-1,L]:
    lig=sum(q[j-1]*q[k-j-1] for j in range(1,k))
    clv=sum((2**(j+1))*q[k+j-1] for j in range(1,L-k+1))
    print(f"  k={k}: 連結支持={lig:.2f}  開裂支持={clv:.4f}  q_k={q[k-1]:.3f}")
print("\n→ γ_c·L≈ln2(0.693), A/N≈0.5, フロント≈L, 最長分子で開裂支持≈0 なら導出確定: c_c→2ln2/L.")
