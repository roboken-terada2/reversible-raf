# -*- coding: utf-8 -*-
"""
raf_meanfield.py — RAF臨界 c=p·N の解析的(平均場)導出。ブートストラップ・パーコレーション。
================================================================================
長さkの分子が利用可能になる確率 q_k の自己無撞着方程式:
  q_1=q_2=1 (食物)
  q_k = 1 - Π_{j=1}^{k-1} (1 - q_j q_{k-j} γ)   (k>=3; いずれかの分解反応が活性なら生成可)
  γ = 1 - exp(-c·A/N)  (反応が利用可能分子に触媒される確率, c=p·N, A=Σ2^k q_k, N=Σ2^k)
全分子が生成される相(高可用)が現れる臨界 c_c を二分探索で求め、L→大での収束値を数値0.52と照合。
依存: numpy。
"""
import sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def fixed_point(L, c, iters=2000):
    n = np.array([2.0**k for k in range(1, L+1)])     # 各長さの分子数
    Ntot = n.sum()
    q = np.ones(L)                                     # q[k-1] = q_k, 高可用から開始
    for _ in range(iters):
        A = (n*q).sum()
        gamma = 1 - np.exp(-c*A/Ntot)
        qn = q.copy()
        for k in range(3, L+1):
            prod = 1.0
            for j in range(1, k):
                prod *= (1 - q[j-1]*q[k-j-1]*gamma)
            qn[k-1] = 1 - prod
        qn[0] = qn[1] = 1.0
        if np.max(np.abs(qn-q)) < 1e-12:
            q = qn; break
        q = qn
    A = (n*q).sum()
    return q, A/Ntot

def critical_c(L, lo=0.01, hi=5.0):
    """高可用相(A/N>0.5)が維持される最小のcを二分探索。"""
    for _ in range(40):
        mid = 0.5*(lo+hi)
        _, frac = fixed_point(L, mid)
        if frac > 0.5: hi = mid
        else: lo = mid
    return 0.5*(lo+hi)

if __name__ == "__main__":
    print("平均場ブートストラップ・パーコレーション: 臨界 c_c(=p_c·N) の L依存")
    print(f"{'L':>3} {'c_c(平均場)':>12} {'A/N at c_c':>10}")
    ccs = []
    for L in range(4, 17):
        cc = critical_c(L); _, fr = fixed_point(L, cc)
        ccs.append((L, cc)); print(f"{L:>3} {cc:>12.4f} {fr:>10.3f}")
    print(f"\nL→大の収束値(平均場 c_c) ≈ {ccs[-1][1]:.3f}")
    print("シミュレーション実測 p_c·N ≈ 0.52 (L=7-11) と照合")
