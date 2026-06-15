# -*- coding: utf-8 -*-
"""raf_meanfield_cleavage.py — 開裂を含む平均場。長さkの分子は連結に加え「長い分子の開裂」でも生成可能。
q_k = 1 - (連結で作れない確率)×(開裂で作れない確率)
  連結: Π_{j=1}^{k-1}(1 - q_j q_{k-j} γ)
  開裂: 親s(長さk+j, mを接頭/接尾に含む)を開裂してmを得る。経路数 2·2^j, 各 active率 q_{k+j}γ
        Π_{j=1}^{L-k}(1 - q_{k+j} γ)^{2^{j+1}}
γ=1-e^{-cA/N}, c=p·N。臨界 c_c(高可用相)を求め、MC(開裂)と照合。"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
sys.stdout.reconfigure(encoding="utf-8")

def fixed_point(L, c, iters=3000):
    n = np.array([2.0**k for k in range(1, L+1)]); Ntot = n.sum()
    q = np.ones(L)
    for _ in range(iters):
        A = (n*q).sum(); gamma = 1 - np.exp(-c*A/Ntot)
        qn = q.copy()
        for k in range(3, L+1):
            lig = 1.0
            for j in range(1, k): lig *= (1 - q[j-1]*q[k-j-1]*gamma)
            clv = 1.0
            for j in range(1, L-k+1):
                routes = 2**(j+1)
                clv *= (1 - q[k+j-1]*gamma)**routes
            qn[k-1] = 1 - lig*clv
        qn[0] = qn[1] = 1.0
        if np.max(np.abs(qn-q)) < 1e-12: q = qn; break
        q = qn
    A = (n*q).sum(); return A/Ntot

def critical_c(L, lo=0.001, hi=5.0):
    for _ in range(44):
        mid = 0.5*(lo+hi)
        if fixed_point(L, mid) > 0.5: hi = mid
        else: lo = mid
    return 0.5*(lo+hi)

if __name__ == "__main__":
    mc = {4:0.066,5:0.125,6:0.250,7:0.238,8:0.210,9:0.180}   # 開裂MC実測
    print(f"{'L':>3} {'平均場c_c(開裂)':>14} {'MC(開裂)':>9}")
    ccs=[]
    for L in range(4, 21):
        cc = critical_c(L); ccs.append((L,cc))
        print(f"{L:>3} {cc:>14.4f} {mc.get(L,'-'):>9}")
    L=np.array([x[0] for x in ccs],float); cc=np.array([x[1] for x in ccs])
    from scipy.optimize import curve_fit
    m=L>=6
    for name,f in [("a/L+b",lambda L,a,b:a/L+b),("a/L",lambda L,a:a/L),("a*L**-c",lambda L,a,c:a*L**-c)]:
        try:
            po,_=curve_fit(f,L[m],cc[m],maxfev=20000,p0=[1,0.1] if f.__code__.co_argcount==3 else [1])
            r2=1-np.var(cc[m]-f(L[m],*po))/np.var(cc[m])
            print(f"  {name:10s} R^2={r2:.4f} params={np.round(po,4)} 極限={f(1e9,*po):.4f}")
        except Exception as e: print(name,e)
