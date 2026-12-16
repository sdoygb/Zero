#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd045_error_budget.py — 筛查协议的误差预算与置信度输入。

三块：
  · T_c 对 λ 的弹性：d ln T_c / d ln λ（AD 形式，μ*=0.10）；
  · 已知系统项：c(λ)（全谱/AD，1.16–1.40）、相身份（1.42/74×）、
    输入坏条目（ZrN/VC/ScN）、3DSC 前瞻（30 式、1.06）；
  · 单候选乘法带：λ 20% × c(λ) × 相身份 1.42 的合成。

输出 `ZeroGPU/results/zd045_error_budget.json`。
"""
from __future__ import annotations

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd045_error_budget.json")

MU = 0.10
A = 1.0 - 0.62 * MU


def elasticity(lam: float) -> float:
    return lam * 1.04 * (A + MU) / (A * lam - MU) ** 2


def main() -> None:
    elas = {}
    for lam in (0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0):
        e = elasticity(lam)
        elas[str(lam)] = {"elasticity": round(e, 3),
                          "factor_10pct": round(math.exp(0.10 * e), 2),
                          "factor_20pct": round(math.exp(0.20 * e), 2)}

    # c(λ)：全谱/AD（notes/zd/2026-11-23_验证_前20材料.md §3）
    c_lam = {"0.5": 1.40, "0.6": 1.28, "0.8": 1.20, "1.0": 1.17,
             "1.5": 1.17, "2.0": 1.29}

    # 单候选乘法带：λ 20% × c(λ) × 相身份 1.42
    band = {}
    for lam in (0.5, 1.0, 2.0):
        f_lam = math.exp(0.20 * elasticity(lam))
        c = c_lam.get(str(lam), 1.20)
        band[str(lam)] = {"lambda_factor": round(f_lam, 2), "c": c,
                          "phase": 1.42,
                          "product": round(f_lam * c * 1.42, 2)}

    out = {
        "meta": {"mu": MU, "source_elasticity": "AD form (Zb072 11.11)",
                 "source_c": "notes/zd/2026-11-23_验证_前20材料.md §3",
                 "source_phase": "Zb072 §11.11"},
        "elasticity": elas,
        "c_lambda": c_lam,
        "phase": {"median": 1.42, "max": 74},
        "input_bad": {"ZrN": [29.5, 9.85], "VC": [28.0, 0.0], "ScN": [20.8, 0.0]},
        "prospective": {"matched_formulas": 30, "median_ratio": 1.06,
                        "outliers": "2–3x, polymorph"},
        "single_candidate_band": band,
    }
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
