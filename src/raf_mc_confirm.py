# -*- coding: utf-8 -*-
"""raf_mc_confirm.py — 可逆RAF: 確率的MC閾値が平均場法則を裏付けるか(小Lで突合せ)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).parent)); sys.stdout.reconfigure(encoding="utf-8")
import raf_extended as RE, raf_meanfield_cleavage as RV
print(f"{'L':>3} {'MC pc·N':>10} {'平均場 c_c':>12}")
for L in [4,5,6,7,8,9]:
    pcN=np.mean([RE.find_pcN(L,K=40,seed=s,cleavage=True)[0] for s in range(3)])
    cc=RV.critical_c(L)
    print(f"{L:>3} {pcN:>10.4f} {cc:>12.4f}")
print("→ 両者が同様に L とともに減少すれば、平均場法則 c_c≈1.35/L→0 を確率的にも支持.")
