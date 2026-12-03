#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb121 核验：游走局部时间的协方差 = Green 函数。

待验公式（对不可约可逆链，π 平稳）：
    M·Cov(ℓ)  →  Σ∞ = 2·diag(π)·Z − diag(π) + ππᵀ,   Z = (I − P + Π)^{-1} − Π
其中 Π = 1πᵀ（每行都是 π）。

三条独立判据
-----------
① 有限 M 的精确协方差（双向求和，不用仿真）是否以 O(1/M) 收敛到 Σ∞；
② iid 情形 P=Π 是否退回 diag(π) − ππᵀ（即 Zb120 的 (1/q)(I−J/q)）；
③ d-正则图上是否等于 (2d/q)L⁺ − (1/q)(I−J/q)；两个硬特例：
   · q=2 单边图（确定性交替）→ 协方差应为 0；
   · 二部图 → Σ∞ 应奇异（交替模方差为零）。

FAIL 语义：任一条不成立 —— 那就是要报的判定（说明公式错了，或适用范围比想的窄）。
"""
import json
import math

import numpy as np

OUT = []


def build(edges, n):
    A = np.zeros((n, n))
    for i, j in edges:
        A[i, j] = A[j, i] = 1
    return A


GRAPHS = {}
# K4
GRAPHS['K4'] = build([(i, j) for i in range(4) for j in range(i + 1, 4)], 4)
# 路径 P4
GRAPHS['P4'] = build([(0, 1), (1, 2), (2, 3)], 4)
# 环 C4（二部）
GRAPHS['C4'] = build([(0, 1), (1, 2), (2, 3), (3, 0)], 4)
# 环 C6（二部）
GRAPHS['C6'] = build([(i, (i + 1) % 6) for i in range(6)], 6)
# 立方体 Q3（3-正则，二部）
Q3 = [(0, 1), (0, 2), (0, 4), (1, 3), (1, 5), (2, 3), (2, 6), (3, 7),
      (4, 5), (4, 6), (5, 7), (6, 7)]
GRAPHS['Q3'] = build(Q3, 8)
# 两顶点单边
GRAPHS['K2'] = build([(0, 1)], 2)
# K5
GRAPHS['K5'] = build([(i, j) for i in range(5) for j in range(i + 1, 5)], 5)


def analyze(name, A, Ms=(8, 16, 32, 64, 128)):
    n = A.shape[0]
    deg = A.sum(axis=1)
    P = A / deg[:, None]
    pi = deg / deg.sum()
    Pi = np.outer(np.ones(n), pi)

    L = np.diag(deg) - A
    Lp = np.linalg.pinv(L)          # 伪逆（作用在 1^⊥ 上）

    Z = np.linalg.inv(np.eye(n) - P + Pi) - Pi
    Sig = 2 * np.diag(pi) @ Z - np.diag(pi) + np.outer(pi, pi)

    # ① 有限 M 精确协方差
    errs = []
    for M in Ms:
        C = M * (np.diag(pi) - np.outer(pi, pi))
        Pk = np.eye(n)
        for k in range(1, M):
            Pk = Pk @ P
            C += (M - k) * (np.diag(pi) @ Pk + Pk.T @ np.diag(pi)
                            - 2 * np.outer(pi, pi))
        C /= M * M
        C *= M                       # M·Cov
        errs.append(float(np.max(np.abs(C - Sig))))

    # ③ d-正则对照
    d_reg = np.allclose(deg, deg[0])
    alt = None
    if d_reg:
        d = deg[0]
        q = n
        alt = (2 * d / q) * Lp - (1 / q) * (np.eye(n) - np.ones((n, n)) / q)
        reg_err = float(np.max(np.abs(Sig - alt)))
    else:
        reg_err = None

    ev = np.sort(np.linalg.eigvalsh(Sig))
    OUT.append({
        'graph': name, 'n': n, 'regular': bool(d_reg),
        'd': float(deg[0]) if d_reg else None,
        'err_vs_formula': errs, 'Ms': list(Ms),
        'err_regular_form': reg_err,
        'eig_min': float(ev[0]), 'eig_max': float(ev[-1]),
        'sigma': Sig.tolist(),
    })
    print(f"{name:4s} n={n} regular={d_reg} "
          f"|Σ∞−公式|={['%.1e' % e for e in errs]} "
          f"{'正则式误差=%.1e' % reg_err if reg_err is not None else ''} "
          f"Σ谱=[{ev[0]:.3e},{ev[-1]:.3e}]")


def main():
    print("① 有限 M 收敛到 Σ∞；③ 正则式对照；Σ 的谱（看是否奇异）\n")
    for name, A in GRAPHS.items():
        analyze(name, A)

    # ② iid 特例
    q = 4
    pi = np.ones(q) / q
    P = np.outer(np.ones(q), pi)          # 每行都是 π
    Pi = P.copy()
    n = q
    Z = np.linalg.inv(np.eye(n) - P + Pi) - Pi
    Sig = 2 * np.diag(pi) @ Z - np.diag(pi) + np.outer(pi, pi)
    iid_th = (1 / q) * (np.eye(q) - np.ones((q, q)) / q)
    print(f"\n② iid（P=Π, q=4）：|Σ∞ − (1/q)(I−J/q)| = "
          f"{np.max(np.abs(Sig - iid_th)):.2e}")

    # 两个硬特例
    k2 = next(o for o in OUT if o['graph'] == 'K2')
    print(f"   K2（确定性交替）：Σ∞ 全零？ max|Σ| = "
          f"{np.max(np.abs(np.array(k2['sigma']))):.2e}")
    c4 = next(o for o in OUT if o['graph'] == 'C4')
    print(f"   C4（二部）：Σ∞ 最小本征值 = {c4['eig_min']:.2e}（应 ≈0 ⟹ 奇异）")
    k4 = next(o for o in OUT if o['graph'] == 'K4')
    s = np.array(k4['sigma'])
    print(f"   K4：Σ∞/(I−J/q) 系数 = "
          f"{s[0,0] - s[0,1]:.6f}（公式 (q−2)/q² = "
          f"{(4 - 2) / 16:.6f}）")

    with open('ZeroGPU/results/zb121_green_covariance.json', 'w') as f:
        json.dump(OUT, f, indent=2, ensure_ascii=False)
    print("\n→ ZeroGPU/results/zb121_green_covariance.json")


if __name__ == '__main__':
    main()
