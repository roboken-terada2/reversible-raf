# -*- coding: utf-8 -*-
"""raf_partial.py — (C) 部分的可逆性: 開裂率 ρ (0=非可逆, 1=全可逆) での閾値 c_c(L,ρ) を発見.
ρ=0 は有限床, ρ=1 は 2ln2/L→0。中間の法則・クロスオーバー長 L*(ρ) を調べる(新規)。"""
import sys, math, numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent)); sys.stdout.reconfigure(encoding="utf-8")

def fixed_point(L, c, rho, iters=3000):
    n=np.array([2.0**k for k in range(1,L+1)]); Nt=n.sum(); q=np.ones(L); lg=math.log
    for _ in range(iters):
        A=(n*q).sum(); g=1-math.exp(-c*A/Nt); qn=q.copy()
        for k in range(3,L+1):
            lig=1.0
            for j in range(1,k): lig*=(1-q[j-1]*q[k-j-1]*g)
            logclv=0.0
            for j in range(1,L-k+1):
                v=1-q[k+j-1]*g
                if v<=1e-300: logclv=-1e18; break
                logclv += rho*(2.0**(j+1))*lg(v)     # 部分可逆: 経路数 ρ·2^{j+1}
            clv=math.exp(logclv) if logclv>-700 else 0.0
            qn[k-1]=1-lig*clv
        qn[0]=qn[1]=1.0
        if np.max(np.abs(qn-q))<1e-12: q=qn;break
        q=qn
    A=(n*q).sum(); return A/Nt

def critical_c(L, rho, lo=1e-4, hi=8.0):
    for _ in range(42):
        m=0.5*(lo+hi)
        if fixed_point(L,m,rho)>0.5: hi=m
        else: lo=m
    return 0.5*(lo+hi)

Ls=[10,16,24,36,50,70]
rhos=[0.0,0.05,0.1,0.2,0.5,1.0]
print("c_c(L, ρ):  行=L, 列=ρ")
print("  L\\ρ  "+" ".join(f"{r:>7.2f}" for r in rhos))
table={}
for L in Ls:
    row=[]
    for r in rhos:
        cc=critical_c(L,r); table[(L,r)]=cc; row.append(cc)
    print(f"  {L:>3}  "+" ".join(f"{v:>7.4f}" for v in row))
print("\nc_c·L (1/Lなら一定に収束, 床なら増大):")
print("  L\\ρ  "+" ".join(f"{r:>7.2f}" for r in rhos))
for L in Ls:
    print(f"  {L:>3}  "+" ".join(f"{table[(L,r)]*L:>7.3f}" for r in rhos))
print(f"\n参考 2ln2={2*math.log(2):.3f}, 非可逆床 γ=1-√3/2≈0.134")
print("→ ρ>0で c_c·L が(大Lで)一定化なら『部分可逆でも閾値消失』。ρ=0のみ c_c·L 増大=床。")
np.savez(Path(__file__).parent/"raf_partial.npz",
         Ls=Ls,rhos=rhos,cc=np.array([[table[(L,r)] for r in rhos] for L in Ls]))
