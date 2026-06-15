# -*- coding: utf-8 -*-
"""raf_bary.py — b元アルファベットへ一般化し閾値係数 lim(c_c·L) の b依存を判定.
n_k=b^k, 開裂経路=2·b^j. c_c·L が ln(b)で増える=情報則, 一定(2ln2)=普遍則(1/2閾値由来).
これで『ln2=アルファベット情報量』が本物か(普遍定数の偶然か)を切り分ける."""
import sys, math, numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent)); sys.stdout.reconfigure(encoding="utf-8")

def fixed_point(L,c,b,iters=2000):
    n=np.array([float(b)**k for k in range(1,L+1)]); Ntot=n.sum(); q=np.ones(L)
    logb=math.log(b)
    for _ in range(iters):
        A=(n*q).sum(); g=1-math.exp(-c*A/Ntot); qn=q.copy()
        for k in range(3,L+1):
            lig=1.0
            for j in range(1,k): lig*=(1-q[j-1]*q[k-j-1]*g)
            # 開裂: Π_j (1-q_{k+j} g)^{2 b^j}  → log空間
            logclv=0.0
            for j in range(1,L-k+1):
                v=1-q[k+j-1]*g
                if v<=1e-300: logclv=-1e18; break
                logclv += 2.0*math.exp(j*logb)*math.log(v)
            clv=math.exp(logclv) if logclv>-700 else 0.0
            qn[k-1]=1-lig*clv
        qn[0]=qn[1]=1.0
        if np.max(np.abs(qn-q))<1e-12: q=qn;break
        q=qn
    A=(n*q).sum(); return A/Ntot

def critical_c(L,b,lo=1e-4,hi=8.0):
    for _ in range(40):
        m=0.5*(lo+hi)
        if fixed_point(L,m,b)>0.5: hi=m
        else: lo=m
    return 0.5*(lo+hi)

print(f"{'b':>3} {'ln(b)':>7} | " + " ".join(f"L={L}:c_c·L" for L in [30,50,80]))
for b in [2,3,4,8]:
    vals=[critical_c(L,b)*L for L in [30,50,80]]
    print(f"{b:>3} {math.log(b):>7.4f} | " + " ".join(f"{v:>10.4f}" for v in vals))
print(f"\n参照: 2ln2={2*math.log(2):.4f}")
print("→ c_c·L が b で不変(≈2ln2)なら普遍則(1/2閾値由来). ln(b)で増えるなら情報則(アルファベット entropy).")
