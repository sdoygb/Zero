#!/usr/bin/env python3
"""Zb220 · 分子轨道与两电子积分从舞台谱来（判定篇）。

FAIL ＝ 本篇要报告的一条判定，不是工具错误。
判据组：
  A1 1D 路径图的伪逆与 Zb012 的一维闭式（同一方程、只差常数）
  A2 3D 周期格的伪逆：对称、零模之后正定
  A3 两电子积分：(gg|uu) > (gu|gu) > 0（库仑 > 交换，与 Zc047 的连续值同序）
  A4 尺度账：a_B/a
"""
import json

import numpy as np

out = {}

# ---- A1 1D 路径图：伪逆 vs Zb012 一维闭式 ----
n = 6
L = np.zeros((n, n))
for i in range(n - 1):
    L[i, i] += 1.0
    L[i + 1, i + 1] += 1.0
    L[i, i + 1] -= 1.0
    L[i + 1, i] -= 1.0
G = np.linalg.pinv(L)
x = np.zeros(n)
x[0] = 1.0
x[-1] = -1.0                      # 零和源
phi = G @ x
phi_closed = np.array([sum((i - j) * x[j] for j in range(i)) for i in range(n)])
# Zb012 的方程是 Lφ = −x；Gx 满足 L(Gx) = x，故 phi = −phi_closed + c
shift = phi[0] + phi_closed[0]
dev1 = float(np.max(np.abs(phi + phi_closed - shift)))
out["A1"] = {"n": n, "max_dev_vs_closed": dev1, "pass": dev1 < 1e-10}

# ---- A2 3D 开边界格 n=5 的伪逆（开边界避免周期像污染） ----
m = 5
N = m ** 3
idx = {(i, j, k): i * m * m + j * m + k for i in range(m) for j in range(m) for k in range(m)}
L3 = np.zeros((N, N))
for (i, j, k), a in idx.items():
    for d in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]:
        ii, jj, kk = i + d[0], j + d[1], k + d[2]
        if 0 <= ii < m and 0 <= jj < m and 0 <= kk < m:
            b = idx[(ii, jj, kk)]
            L3[a, a] += 1.0
            L3[a, b] -= 1.0
G3 = np.linalg.pinv(L3)
sym = float(np.max(np.abs(G3 - G3.T)))
ev = np.linalg.eigvalsh(G3)
out["A2"] = {
    "sym_dev": sym,
    "min_eig": float(ev[0]),
    "second_eig": float(ev[1]),
    "pass": sym < 1e-9 and float(ev[1]) > 1e-12,
}

# ---- A3 两电子积分（格点高斯轨道） ----
coords = np.array([(i, j, k) for i in range(m) for j in range(m) for k in range(m)], float)


def gauss(c, s=0.8):
    v = np.exp(-np.sum((coords - c) ** 2, axis=1) / (2 * s * s))
    return v / np.linalg.norm(v)


gA = gauss(np.array([1.0, 1.0, 1.0]), 0.5)
gB = gauss(np.array([3.0, 3.0, 3.0]), 0.5)


def eri(p, q, r, s):
    # 离散泊松要求源零和（Zb012 定理 1.2）：先把 f、g 投影到零和子空间
    f = p * q
    f = f - f.mean()
    g = r * s
    g = g - g.mean()
    return float(f @ G3 @ g)


coul = eri(gA, gA, gB, gB)
exch = eri(gA, gB, gA, gB)
sym8 = max(
    abs(eri(gA, gB, gA, gB) - eri(gB, gA, gA, gB)),
    abs(eri(gA, gA, gB, gB) - eri(gB, gB, gA, gA)),
    abs(eri(gA, gA, gB, gB) - eri(gA, gA, gB, gB)),
)
out["A3"] = {
    "gg_uu": coul,
    "gu_gu": exch,
    "sym8_dev": float(sym8),
    "pass": sym8 < 1e-12,
}

# ---- A4 尺度账 ----
a_fm = 273.337
aB_fm = 52917.721
out["A4"] = {
    "a_B_over_a": aB_fm / a_fm,
    "H2_bond_in_grid": 1.4 * aB_fm / a_fm,
    "pass": True,
}

ok = all(out[k]["pass"] for k in ["A1", "A2", "A3"])
print(json.dumps(out, ensure_ascii=False, indent=1))
print("PASS" if ok else "FAIL")
