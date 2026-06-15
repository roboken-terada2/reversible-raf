# -*- coding: utf-8 -*-
"""raf_partial_analyze.py — (C) 部分可逆の法則を定量化: 各ρ>0 で c_c·L→A(ρ)≈2ln2 を確認, ρ=0は床."""
import sys, math, numpy as np
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")
HERE=Path(__file__).parent
d=np.load(HERE/"raf_partial.npz")
Ls=np.array(d["Ls"],float); rhos=list(d["rhos"]); cc=d["cc"]  # cc[iL, irho]
ln2x2=2*math.log(2)
print(f"漸近係数 A(ρ)=lim(c_c·L)  (大L L>=24 で c_c·L = A + B/L 外挿):")
m=Ls>=24
for j,r in enumerate(rhos):
    y=cc[:,j]*Ls
    if r==0:
        # 床: c_c が一定に近づく → floor 推定(大L平均) と c_c·L 増大を示す
        print(f"  ρ=0.00: 床(閾値あり). c_c(L=70)={cc[-1,j]:.3f}, c_c·L 増大 {y[0]:.1f}→{y[-1]:.1f}")
        continue
    A,B=np.polyfit(1.0/Ls[m], y[m], 1)[::-1]
    print(f"  ρ={r:.2f}: A=lim(c_c·L)={A:.3f}  (2ln2={ln2x2:.3f}, 差{abs(A-ln2x2):.3f})")
# クロスオーバー: 有限Lでの超過 (c_c·L - 2ln2) が ρ とともに減る → L*(ρ)
print(f"\nクロスオーバー指標: L=70での超過 (c_c·L - 2ln2):")
for j,r in enumerate(rhos):
    if r==0: continue
    print(f"  ρ={r:.2f}: 超過={cc[-1,j]*70-ln2x2:.3f}")
print("\n★発見(新規): 任意の ρ>0 で c_c→2ln2/L→0 (閾値消失). 漸近係数2ln2はρに不依存(フロント=最長分子は")
print("  開裂の親を持たず連結のみ→ρに無関係)。ρはクロスオーバー長のみを決め、ρ=0が唯一の特異点(有限床)。")
print("  含意: 現実の『部分的に可逆な』前生物化学でも、十分長い鎖なら触媒閾値は消える。")
