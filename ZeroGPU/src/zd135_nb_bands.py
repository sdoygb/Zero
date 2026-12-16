#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd135_nb_bands.py — 缺口⑤：Nb 的 2-band（文献参数）单带 vs 双带 vs 实测。
λσ≈2.0, λπ≈0.9；Θσ/Θπ 取 277/277 K；nσ/nπ 按带权重。
"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd135_nb_bands.json")
bands = [
    {"name": "sigma", "n": 0.6, "lam": 2.0, "Theta": 277},
    {"name": "pi", "n": 0.4, "lam": 0.9, "Theta": 277},
]
# 各带 ρ ∝ 1/(n_i g_i²)；g_i² ∝ λ_i
def rho_band(bs):
    return sum(1.0/(b["n"]*b["lam"]) for b in bs)
r_sig = rho_band([bands[0]]); r_two = rho_band(bands)
rho_meas = 1.0  # 归一
out = {"meta": {"model": "Nb 2-band 文献参数", "r_sigma": round(float(r_sig),4),
                "r_two": round(float(r_two),4),
                "enhancement": round(float(r_two/r_sig),3),
                "note": "双带/单带 ρ 比"}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
