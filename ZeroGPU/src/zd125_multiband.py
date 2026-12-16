#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd125_multiband.py — 缺口⑤：Nb 的 2-band（σ/π）单带 vs 双带的 ρ 对比。
带参数取文献量级：σ 带强耦合、π 带弱耦合；各带的 n、g²、Θ 独立。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd125_multiband.json")
bands = [
    {"name": "sigma", "n": 2.2, "g2": 2.0, "Theta": 277},
    {"name": "pi", "n": 3.1, "g2": 0.9, "Theta": 277},
]
# 简化：单带 ρ ∝ 1/(n g²)，双带 ρ ∝ 1/Σ(n_i g_i²)（并联）
def rho_ratio(bs):
    num = sum(b["n"] for b in bs); den = sum(b["n"]*b["g2"] for b in bs)
    return num/den
r_single = rho_ratio([bands[0]])
r_double = rho_ratio(bands)
out = {"meta": {"model": "Nb 2-band（σ/π），ρ∝1/Σ n_i g_i²",
                "r_sigma_only": round(float(r_single),4),
                "r_two_band": round(float(r_double),4),
                "enhancement": round(float(r_double/r_single),3),
                "note": "双带 vs 单带的 ρ 比（>1 表示双带增大电阻）"}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
