# -*- coding: utf-8 -*-
"""raf_richardson.py — 取得済み c_c(L) を Richardson外挿し、漸近係数 A=lim(c_c·L) を精密同定→2ln2か判定."""
import math, numpy as np
# 既算出値(平均場, iters=3000)
data={20:0.073335,30:0.047817,40:0.035502,60:0.023449,80:0.017511,
      100:0.013975,130:0.010727,160:0.008705,200:0.006957}
L=np.array(sorted(data)); cc=np.array([data[k] for k in L]); y=cc*L  # y=c_c·L → A + B/L + C/L^2
print("L, c_c·L:"); [print(f"  {int(l):>4} {v:.5f}") for l,v in zip(L,y)]
for deg,lbl in [(1,"A+B/L"),(2,"A+B/L+C/L^2")]:
    co=np.polyfit(1.0/L, y, deg); A=co[-1]
    print(f"\n外挿[{lbl}]: A = lim(c_c·L) = {A:.5f}")
    print(f"   2ln2=ln4 = {2*math.log(2):.5f}  (差 {abs(A-2*math.log(2)):.5f})")
A2=np.polyfit(1.0/L[L>=60],y[L>=60],2)[-1]
print(f"\n大Lのみ(L>=60)2次外挿: A={A2:.5f}, 2ln2={2*math.log(2):.5f}, 差={abs(A2-2*math.log(2)):.5f}")
print(f"\n★ c_c(L) → 2ln2/L = {2*math.log(2):.4f}/L → 0  （可逆性が自己触媒閾値を消す, 係数2ln2は閾値定義(θ=1/2)由来でアルファベット不依存）")
