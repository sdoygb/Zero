#!/usr/bin/env python3
"""Zb221 · FCI 大系统：舞台版积分 vs 直接积分（判定篇）。

FAIL ＝ 本篇要报告的一条判定，不是工具错误。
B1 单分子：稠密 1/r 核 K 与舞台核 G=L⁺ 的 ERI 批量时间（同阶）
B2 多分子：G 复用 vs 每分子重建核（G 与分子无关，可复用）
B3 组态图：非零元 / D² 随链长（大系统的瓶颈在边数，不在积分）
"""
import json
import math
import time

import numpy as np


def chain_L(n):
    L = np.zeros((n, n))
    for i in range(n - 1):
        L[i, i] += 1.0
        L[i + 1, i + 1] += 1.0
        L[i, i + 1] -= 1.0
        L[i + 1, i] -= 1.0
    return L


def gauss(n, c, s=1.5):
    x = np.arange(n, dtype=float)
    v = np.exp(-(x - c) ** 2 / (2 * s * s))
    return v / np.linalg.norm(v)


out = {}
n = 128
L = chain_L(n)
G = np.linalg.pinv(L)
x = np.arange(n, dtype=float)
K = 1.0 / np.abs(x[:, None] - x[None, :] + 1e-9)

rhos = [gauss(n, 16.0 * i + 8.0) for i in range(8)]
pairs = [(i, j) for i in range(8) for j in range(i, 8)]
dens = []
for (i, j) in pairs:
    f = rhos[i] * rhos[j]
    f = f - f.mean()
    f = f / np.linalg.norm(f)
    dens.append(f)


def bench(M):
    t0 = time.time()
    s = 0.0
    for a in dens:
        for b in dens:
            s += float(a @ M @ b)
    return time.time() - t0


# B1：K 与 G 两条路径的批量 ERI 时间
tK = bench(K)
tG = bench(G)
out["B1"] = {
    "n_grid": n,
    "n_eri": len(dens) ** 2,
    "t_K": tK,
    "t_G": tG,
    "ratio_G_over_K": tG / max(tK, 1e-12),
    "pass": tG / max(tK, 1e-12) < 3.0,
}

# B2：多分子——G 与分子无关可复用；K 每分子重建
Nmol = 20
t0 = time.time()
for _ in range(Nmol):
    Kk = 1.0 / np.abs(x[:, None] - x[None, :] + 1e-9)
    _ = float(dens[0] @ Kk @ dens[1])
tA = time.time() - t0
t0 = time.time()
for _ in range(Nmol):
    _ = float(dens[0] @ G @ dens[1])
tB = time.time() - t0
out["B2"] = {
    "n_mol": Nmol,
    "t_rebuild_K": tA,
    "t_G_reuse": tB,
    "speedup": tA / max(tB, 1e-12),
    "pass": tA / max(tB, 1e-12) > 1.0,
}

# B3：Hubbard 链的组态图：非零元 / D²
res = []
for Lc in [6, 8, 10]:
    D = math.comb(Lc, Lc // 2) ** 2
    nu = Lc // 2
    single = 2 * nu * (Lc - nu)
    nz = D * (1 + single + single * (single - 1) // 2)
    res.append(
        {
            "L": Lc,
            "D": D,
            "single": single,
            "nz_bound": nz,
            "density": nz / D**2,
        }
    )
out["B3"] = res

ok = out["B1"]["pass"] and out["B2"]["pass"]
print(json.dumps(out, ensure_ascii=False, indent=1))
print("PASS" if ok else "FAIL")
