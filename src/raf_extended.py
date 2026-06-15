# -*- coding: utf-8 -*-
"""raf_extended.py — ①模型拡張: 開裂反応・非一様触媒。c_c·N が基準(連結+一様)から変わるか調べる。
一般化has_RAF: 反応=(反応物tuple, 生成物tuple)。触媒は重み付き可。"""
import sys
from pathlib import Path
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def build(Lmax, food_len=2, cleavage=False):
    mols = [format(k, f"0{L}b") for L in range(1, Lmax+1) for k in range(2**L)]
    idx = {s: i for i, s in enumerate(mols)}
    reactions = []
    for a in mols:
        for b in mols:
            if len(a)+len(b) <= Lmax:
                reactions.append(((idx[a], idx[b]), (idx[a+b],)))   # 連結
                if cleavage:
                    reactions.append(((idx[a+b],), (idx[a], idx[b])))  # 開裂(逆)
    food = set(i for i, s in enumerate(mols) if len(s) <= food_len)
    lens = np.array([len(s) for s in mols], float)
    return len(mols), reactions, food, lens

def has_RAF(N, reactions, food, p, rng, weights=None):
    nr = len(reactions); cat = [None]*nr
    if weights is None:
        ks = rng.binomial(N, p, nr)
        for i in range(nr):
            if ks[i] > 0: cat[i] = set(rng.choice(N, int(min(ks[i], N)), replace=False).tolist())
    else:
        wsum = weights.sum(); pr = weights/wsum
        ks = rng.poisson(p*wsum, nr)                       # 期待触媒数 = p*Σw = p*N (mean w=1)
        for i in range(nr):
            if ks[i] > 0: cat[i] = set(rng.choice(N, int(min(ks[i], N)), replace=False, p=pr).tolist())
    R = list(range(nr))
    while True:
        avail = set(food); grew = True
        while grew:
            grew = False
            for i in R:
                react, prod = reactions[i]
                if all(x in avail for x in react) and not all(x in avail for x in prod):
                    avail.update(prod); grew = True
        newR = [i for i in R if all(x in avail for x in reactions[i][0]) and cat[i] is not None and (cat[i] & avail)]
        if len(newR) == len(R): break
        R = newR
    return len(R) > 0

def find_pcN(Lmax, K=40, seed=0, cleavage=False, weighted=False, lo=1e-5, hi=0.5):
    N, reactions, food, lens = build(Lmax, cleavage=cleavage)
    w = (lens/lens.mean()) if weighted else None
    for _ in range(16):
        mid = (lo*hi)**0.5; rng = np.random.default_rng(seed)
        pr = sum(has_RAF(N, reactions, food, mid, rng, w) for _ in range(K))/K
        if pr < 0.5: lo = mid
        else: hi = mid
    pc = (lo*hi)**0.5
    return pc*N, N, len(reactions)

if __name__ == "__main__":
    print("拡張模型での 臨界 c_c=p_c·N の比較")
    print(f"{'L':>3} {'基準(連結/一様)':>16} {'+開裂':>10} {'長さ重み触媒':>14}")
    for L in (5, 6, 7):
        base = find_pcN(L, K=40, seed=1)[0]
        clv = find_pcN(L, K=40, seed=1, cleavage=True)[0]
        wt = find_pcN(L, K=40, seed=1, weighted=True)[0]
        print(f"{L:>3} {base:>16.3f} {clv:>10.3f} {wt:>14.3f}")
    print("\n判定: c_c·N が変種間で同程度なら『パーコレーション閾値はモデル詳細に頑健(普遍的)』、")
    print("      大きく違えば『閾値はモデル依存』=新しいスケーリングの余地。")
