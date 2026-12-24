#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd054_multimode.py — Zd054 的多带/多模扩展核验。

对若干独立通道 i（权重 w_i=lambda_i/lambda），每通道 lambda_i=C_i(x_i+y_i)^2，
均匀应变下（C_i、Xi_i 不变、n_i 常数）：
  d ln lambda / d ln a = 2 * sum_i w_i n_i x_i/(x_i+y_i)
  d ln lambda / d ln V = (2/3) * sum_i w_i n_i eta_i
输出：ZeroGPU/results/zd054_multimode.json
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "ZeroGPU" / "results" / "zd054_multimode.json"


def channel_lam(a, Xi0, n, e, C, t0=1.0, a0=1.0):
    t = t0 * (a / a0) ** (-n)
    x = Xi0 / t
    y = n * e
    return C * (x + y) ** 2


def main():
    rng = np.random.default_rng(1)
    rows = []
    ok = True
    for trial in range(20):
        m = int(rng.integers(2, 5))
        Xi0 = rng.uniform(0.05, 1.0, m)
        n = rng.uniform(1.5, 5.5, m)
        e = rng.uniform(0.05, 0.8, m)
        C = rng.uniform(0.5, 2.0, m)
        a = np.linspace(0.999, 1.001, 401)
        lam = sum(channel_lam(a, Xi0[i], n[i], e[i], C[i]) for i in range(m))
        slope_num = float(np.gradient(np.log(lam), np.log(a))[200])
        # analytic at a=1
        lam0 = np.array([channel_lam(np.array([1.0]), Xi0[i], n[i], e[i], C[i])[0] for i in range(m)])
        w = lam0 / lam0.sum()
        x = Xi0.copy()
        y = n * e
        eta = x / (x + y)
        slope_exact = float(2 * np.sum(w * n * eta))
        rel = abs(slope_num - slope_exact) / max(1e-12, abs(slope_exact))
        ok &= rel < 5e-3
        rows.append({"trial": trial, "n_channels": m, "slope_num": round(slope_num, 6),
                     "slope_exact": round(slope_exact, 6), "rel_err": round(rel, 6),
                     "phi_V_exact": round(slope_exact / 3, 6)})
    # MgB2 example: two channels n=4,5, eta=0.8,1.0, equal weights
    ex = {"weights": [0.5, 0.5], "n": [4.0, 5.0], "eta": [0.8, 1.0]}
    ex["slope_lnA"] = 2 * (0.5 * 4 * 0.8 + 0.5 * 5 * 1.0)
    ex["phi_lnV"] = ex["slope_lnA"] / 3
    out = {"rows": rows, "max_rel_err": max(r["rel_err"] for r in rows),
           "MgB2_example": ex, "PASS": bool(ok)}
    OUT.write_text(json.dumps(out, ensure_ascii=False, indent=2))
    print(json.dumps({k: out[k] for k in ("max_rel_err", "MgB2_example", "PASS")}, ensure_ascii=False, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
