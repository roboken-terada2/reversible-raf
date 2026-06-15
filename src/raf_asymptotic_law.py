# -*- coding: utf-8 -*-
"""raf_asymptotic_law.py — B深掘り: 可逆RAF閾値の漸近係数 A=lim(c_c·L) を精密同定.
大Lまで平均場 c_c(L) を計算し c_c·L の収束先を見る. 認識可能な定数(2ln2, √3-1, 1/(...)等)か判定."""
import sys, math
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).parent)); sys.stdout.reconfigure(encoding="utf-8")
import raf_meanfield_cleavage as RV
Ls=[100,150,200,300,500,700,1000]
print(f"{'L':>4} {'c_c':>10} {'c_c·L':>10} {'c_c·L^2-項補正':>14}")
rows=[]
for L in Ls:
    c=RV.critical_c(L); rows.append((L,c));
    print(f"{L:>4} {c:>10.6f} {c*L:>10.5f}")
Ls_a=np.array([r[0] for r in rows],float); cc=np.array([r[1] for r in rows])
# c_c·L = A + B/L  → 線形回帰 (大L)
x=1.0/Ls_a; y=cc*Ls_a
A,B=np.polyfit(x,y,1)[::-1]  # y = A + B*x
print(f"\nc_c·L = A + B/L  →  A={A:.5f},  B={B:.4f}  (A=lim c_c·L)")
print("認識可能な定数との比較:")
for nm,val in [("2 ln2",2*math.log(2)),("ln2",math.log(2)),("√3-1",math.sqrt(3)-1),
               ("1/(2-√3)",1/(2-math.sqrt(3))),("4/3",4/3),("√2",math.sqrt(2)),("3/2",1.5),("φ-1",(math.sqrt(5)-1)/2)]:
    print(f"  {nm:10s} = {val:.5f}   (差 {abs(val-A):.4f})")
print(f"\n→ A が定数X に一致すれば法則: c_c(L) ≈ X/L → 0 (可逆性が閾値を消す, 係数X解析的).")
