#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd042_identifiability.py — λ 的两个通道：可识别性与结构界。

链（Zd009/014/021）：
  λ = C (Ξ_d/t + n ε_F/t)^2 = C (x + y)^2,  C = c_N κ² g_L.
七材料表（a、t、n_H、λ、n_eff）来自 Zd020 §5.5；本脚本算：
  · n_eff = sqrt(λ/C)（C=1.366）；
  · 结构 x 带：x ∈ [0.18, 0.61] · e²/(a t)（Zd021 §3.5）；
  · y 的上界：|y| ≤ n_H · |ε_F/t|，取 |ε_F/t| = 1/2/3；
  · λ 的结构界：[0, C (x_max + y_max)^2]。
输出 `ZeroGPU/results/zd042_identifiability.json`。
"""
from __future__ import annotations

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd042_identifiability.json")

C_N = 0.1427
KAPPA2 = 9.57
C = C_N * KAPPA2  # g_L = 1 -> 1.366
E2 = 14.4  # eV·Å

# a (Å), t_bare (eV), n_H, λ (表), n_eff (C=1.37 的表值)
MAT = [
    ("C", 3.567, 2.87, 2, 0.259, 0.43),
    ("Si", 5.431, 1.24, 2, 0.209, 0.39),
    ("W", 3.165, 3.64, 5, 0.337, 0.50),
    ("Ta", 3.306, 3.34, 5, 0.778, 0.76),
    ("Nb", 3.301, 3.35, 5, 0.860, 0.79),
    ("Mo", 3.147, 3.68, 5, 0.695, 0.71),
    ("Cu", 3.615, 2.79, 2, 0.158, 0.34),
]


def main() -> None:
    rows = []
    for name, a, t, nH, lam, neff_tab in MAT:
        neff = math.sqrt(lam / C)
        e2at = (E2 / a) / t
        x_lo, x_hi = 0.18 * e2at, 0.61 * e2at
        row = {"material": name, "a_A": a, "t_eV": t, "n_H": nH,
               "lam": lam, "n_eff_tab": neff_tab, "n_eff_calc": round(neff, 3),
               "e2_at_eV": round(e2at, 3),
               "x_lo": round(x_lo, 3), "x_hi": round(x_hi, 3),
               "y_max": {}, "lam_max": {}}
        for cap in (1.0, 2.0, 3.0):
            ymax = nH * cap
            lmax = C * (x_hi + ymax) ** 2
            row["y_max"][str(cap)] = round(ymax, 3)
            row["lam_max"][str(cap)] = round(lmax, 2)
        rows.append(row)

    band = {}
    for cap in (1.0, 2.0, 3.0):
        xmax = max(r["x_hi"] for r in rows)
        ymax = max(r["n_H"] for r in rows) * cap
        band[str(cap)] = {"x_max": round(xmax, 3), "y_max": round(ymax, 3),
                          "lam_upper": round(C * (xmax + ymax) ** 2, 2),
                          "lam_lower": 0.0}

    out = {"meta": {"C": round(C, 3), "c_N": C_N, "kappa2": KAPPA2,
                    "x_band": [0.18, 0.61], "source": "Zd020 §5.5, Zd021 §3.5"},
           "rows": rows, "band": band}
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
