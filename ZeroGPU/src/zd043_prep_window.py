#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd043_prep_window.py — 界面的制备窗口：冻结温度与几何窗口。

冻结温度（Zd006／Zd017 的寿命公式反演）：
  τ = τ0 exp(E_a / k_B T)  =>  T_f(E_a; τ) = E_a / [k_B ln(τ/τ0)].
  制备时 τ = τ_prep（生长时间）；工作时 τ = τ_op（1 年）。
几何窗口（Zd028）：f = min(1, 2ξ/d)，要求 d_chem < 2ξ。

输出 `ZeroGPU/results/zd043_prep_window.json`。
"""
from __future__ import annotations

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd043_prep_window.json")

KB = 8.617333e-5  # eV/K
TAU0 = 2.07e-14   # s, Zd006 的结构选择
EA = (1.5, 2.0, 2.5, 3.0, 3.6, 4.0)
TAUS = {"1 min": 60.0, "1 h": 3600.0, "1 day": 86400.0,
        "1 year": 3.156e7, "100 year": 3.156e9}


def tf(ea: float, tau: float) -> float:
    return ea / (KB * math.log(tau / TAU0))


def main() -> None:
    table = {}
    for name, tau in TAUS.items():
        table[name] = {str(ea): round(tf(ea, tau), 1) for ea in EA}

    # 几何窗口：2ξ at 300/50/20 K（Zd028 的表，v_F 两端）
    xi = {
        "300 K": [2.1, 6.1],
        "50 K": [12.7, 36.7],
        "20 K": [63.5, 183.7],
    }
    geom = {}
    for T, (lo, hi) in xi.items():
        geom[T] = {"2xi_min_nm": round(2 * lo, 1), "2xi_max_nm": round(2 * hi, 1)}
    dchem = [2.0, 5.0, 10.0, 15.0]
    window = {}
    for T, g in geom.items():
        window[T] = {str(d): (d < g["2xi_min_nm"]) for d in dchem}

    out = {"meta": {"k_B_eV_K": KB, "tau0_s": TAU0,
                    "source": "Zd006/Zd017 寿命公式；Zd028 几何"},
           "T_freeze_K": table,
           "operating_1yr": {str(ea): round(tf(ea, 3.156e7), 1) for ea in EA},
           "geometry": geom, "window_dchem": window,
           "cvd_reference_K": 1200.0}
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
