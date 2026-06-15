# -*- coding: utf-8 -*-
"""raf_reversible_law.py — B: 可逆的自己触媒(RAF, cleavage)の正確な閾値法則を発見.
可逆平均場 c_c(L) を大Lまで生成し、漸近法則を記号候補で同定. c_c→0(閾値消失)か, 正確な式は?
これが解ければ起源研究の本物の新法則(可逆性が自己触媒閾値を消す/消さない, とその法則)."""
import sys, math
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit
sys.path.insert(0,str(Path(__file__).parent)); sys.stdout.reconfigure(encoding="utf-8")
import raf_meanfield_cleavage as RV

Ls=np.array([8,10,12,14,16,18,20,24,28,32,40,48,56,64,80])
print("可逆系 閾値 c_c(L) を生成中...")
cc=np.array([RV.critical_c(int(L)) for L in Ls])
for L,c in zip(Ls,cc): print(f"  L={L:>3}  c_c={c:.5f}")

# 候補法則(漸近形)をフィットし比較
def fit(name,f,p0):
    try:
        po,_=curve_fit(f,Ls,cc,p0=p0,maxfev=20000)
        pred=f(Ls,*po); ss=1-np.sum((cc-pred)**2)/np.sum((cc-cc.mean())**2)
        lim=f(np.array([1e9]),*po)[0]
        return name,ss,po,lim
    except Exception as e: return name,-1,None,None
cands=[
 ("A/L",            lambda L,A:A/L,                 [1.0]),
 ("A/L + B",        lambda L,A,B:A/L+B,             [1.0,0.1]),
 ("A/L^p",          lambda L,A,p:A/L**p,            [1.0,1.0]),
 ("A/L^p + B",      lambda L,A,p,B:A/L**p+B,        [1.0,1.0,0.05]),
 ("A/ln L",         lambda L,A:A/np.log(L),         [1.0]),
 ("A/(L ln L)",     lambda L,A:A/(L*np.log(L)),     [1.0]),
 ("A exp(-bL)",     lambda L,A,b:A*np.exp(-b*L),    [1.0,0.05]),
 ("A/L + B/L^2",    lambda L,A,B:A/L+B/L**2,        [1.0,1.0]),
]
res=sorted([fit(*c) for c in cands],key=lambda r:-r[1])
print(f"\n{'法則':16s} {'R^2':>8} {'L→∞極限':>12}  パラメータ")
for nm,ss,po,lim in res:
    if ss>0: print(f"{nm:16s} {ss:>8.5f} {lim:>12.5f}  {np.round(po,4)}")
best=res[0]
print(f"\n★最良法則: c_c(L) ≈ {best[0]}  (R^2={best[1]:.5f}), L→∞極限={best[3]:.5f}, params={np.round(best[2],4)}")
zero = "→ c_c→0: 可逆性は自己触媒閾値を【消す】(革命的)" if best[3]<0.02 else f"→ c_c→有限床 {best[3]:.3f}: 閾値は残る"
print(zero)
print("(参考)母関数導出 γ_c=1-√3/2=0.134 は連結系の床. 可逆系で床が0なら新法則.")
np.savez(Path(__file__).parent/"raf_reversible_law.npz",L=Ls,cc=cc,best=str(best[0]),R2=best[1],limit=best[3])
