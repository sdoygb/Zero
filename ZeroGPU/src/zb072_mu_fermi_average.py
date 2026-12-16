#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zb072_mu_fermi_average.py —— Zb072 §11 的 μ* 链修正：半满三维简立方舞台的
(1) 半满态密度 c_N（单自旋）与总态密度 2c_N；
(2) 费米面平均 <1/(q^2+kappa^2)>_FS 与 μ(ē²) 曲线（不经 1/(<q²>+kappa^2) 近似）；
(3) 与旧表（N0=0.3713 的精确平均）对照，并给出修正后的 μ(ē²) 表。

口径：
  ε_k = -2t (cos kx + cos ky + cos kz)（= t λ_k - 2dt，Zb005 谱，d=3，t 为单位）
  半满 ε_F = 0；费米面 ε_k = 0；q = k - k'（BZ 坐标直接相减，不折叠）
  N(0) = 2 c_N（双自旋，屏蔽 dn/dμ 与 μ 用同一 N(0)）
  ē² = e²/(a t)；κ²(a²) = 4π ē² N(0)
  μ(ē²) = N(0) · 4π ē² · ⟨ 1/(q² + 4π ē² N(0)) ⟩_FS

输出：ZeroGPU/results/zb072_mu_fermi_average.json
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "results", "zb072_mu_fermi_average.json")

C_N = 0.1427          # 单自旋、半满、三维简立方、t=1
N_TOTAL = 2.0 * C_N   # 双自旋（屏蔽用）
SEEDS = (101, 202, 303, 404)
M_FS = 3000
DELTA = 0.004
QMAX = 3.0 * (2.0 * math.pi) ** 2 + 0.1
NBINS = 2400
E2_TABLE = [0.5, 1.0, 1.6, 2.5, 4.0, 10.0]


def fs_hist(seed: int):
    rng = np.random.default_rng(seed)
    # 均匀 k 抽样 + |ε|<δ 接收 => 正确费米面测度 dS/|∇ε|
    pts = []
    while sum(len(x) for x in pts) < M_FS * 3:
        k = rng.uniform(-math.pi, math.pi, size=(2_000_000, 3))
        e = -(np.cos(k[:, 0]) + np.cos(k[:, 1]) + np.cos(k[:, 2]))
        pts.append(k[np.abs(e) < DELTA])
    pts = np.concatenate(pts)
    pts = pts[rng.choice(len(pts), M_FS, replace=False)]
    width = QMAX / NBINS
    hist = np.zeros(NBINS)
    q2sum, cnt = 0.0, 0
    for i in range(M_FS):
        d = pts - pts[i]
        q2 = np.sum(d * d, axis=1)
        q2[i] = np.inf
        q2 = q2[np.isfinite(q2)]
        hist += np.bincount(np.minimum((q2 / width).astype(int), NBINS - 1), minlength=NBINS)
        q2sum += q2.sum()
        cnt += len(q2)
    return hist, q2sum / cnt


def mu_from_hist(w, cent, e2, n_total):
    k2 = 4.0 * math.pi * e2 * n_total
    return n_total * 4.0 * math.pi * e2 * float(np.sum(w / (cent + k2)))


def main():
    hists = []
    q2s = []
    for s in SEEDS:
        h, q2 = fs_hist(s)
        hists.append(h / h.sum())
        q2s.append(q2)
    w = np.mean(hists, axis=0)
    width = QMAX / NBINS
    cent = (np.arange(NBINS) + 0.5) * width

    # 收敛：逐 seed 的 μ 表
    seed_mu = []
    for h in hists:
        seed_mu.append([mu_from_hist(h, cent, e2, N_TOTAL) for e2 in E2_TABLE])
    seed_mu = np.array(seed_mu)
    spread = (seed_mu.max(axis=0) - seed_mu.min(axis=0)) / seed_mu.mean(axis=0)

    # 旧表复现（N0=0.3713，精确平均）
    old_table = {0.5: 0.177, 1.0: 0.273, 1.6: 0.356, 2.5: 0.446, 4.0: 0.546, 10.0: 0.732}
    old_repro = {str(e): round(mu_from_hist(w, cent, e, 0.3713), 4) for e in E2_TABLE}

    # 稠密表（用于链的插值/复算）：x 从 0.02 到 50 对数网格 + 0.02 线性细网格
    xs = np.unique(np.concatenate([np.logspace(-2, math.log10(50), 160),
                                   np.linspace(0.02, 3.0, 150)]))
    mus = [mu_from_hist(w, cent, float(x), N_TOTAL) for x in xs]
    table = {f"{x:.8g}": round(float(m), 8) for x, m in zip(xs, mus)}

    out = {
        "meta": {
            "stage": "3D simple cubic tight binding, half filling, t=1",
            "q_convention": "q = k - k' in BZ coordinates (unfolded)",
            "spin": "N(0)=2*c_N (both spins; TF screening and mu use same N(0))",
            "c_N_single_spin": C_N,
            "N_total": N_TOTAL,
            "seeds": list(SEEDS), "M_FS": M_FS, "delta": DELTA,
            "n_bins": NBINS, "q2_max": QMAX,
        },
        "avg_q2_FS": round(float(np.mean(q2s)), 4),
        "avg_q2_per_seed": [round(float(x), 4) for x in q2s],
        "mu_table": {str(e): round(mu_from_hist(w, cent, e, N_TOTAL), 4) for e in E2_TABLE},
        "mu_table_seed_spread_rel": [round(float(x), 5) for x in spread],
        "mu_table_seed_spread_max": round(float(spread.max()), 5),
        "old_table_N03713_reproduced": old_repro,
        "old_table_published": {str(k): v for k, v in old_table.items()},
        "mu_dense_x": [round(float(x), 8) for x in xs],
        "mu_dense": [round(float(m), 8) for m in mus],
        "mu_1185": round(mu_from_hist(w, cent, 1.185, N_TOTAL), 4),
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("mu_dense_x", "mu_dense", "old_table_published")}, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
