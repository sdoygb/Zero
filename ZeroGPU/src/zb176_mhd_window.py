#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb176：MHD 运行窗口的三个边界（q、β_N、n/n_GW）.

只用定义式算三个设计点的边界位置；MHD 判据本身（q>2、β_N<3、Δ'<0）是外部 F。
输出：ZeroGPU/results/zb176_mhd_window.json
"""
import json
import math

OUT = "ZeroGPU/results/zb176_mhd_window.json"
mu0 = 4.0 * math.pi * 1e-7
e = 1.602176634e-19

machines = {
    "ITER": dict(R=6.2, a=2.0, B=5.3, Ip=15.0, n=1.0e20, T=8.8, kappa=1.7),
    "SPARC": dict(R=1.85, a=0.57, B=12.2, Ip=8.7, n=3.0e20, T=10.0, kappa=1.7),
    "DEMO": dict(R=9.0, a=2.9, B=6.0, Ip=18.0, n=1.0e20, T=12.0, kappa=1.65),
}

res = {}
for name, m in machines.items():
    q_cyl = 2.0 * math.pi * m["a"] ** 2 * m["B"] / (mu0 * m["R"] * m["Ip"] * 1e6)
    p = 2.0 * m["n"] * m["T"] * 1e3 * e
    beta = 2.0 * mu0 * p / m["B"] ** 2
    betaN = beta * m["a"] * m["B"] / m["Ip"] * 100.0
    nGW = m["Ip"] / (math.pi * m["a"] ** 2)
    res[name] = dict(q_cyl=q_cyl, beta=beta, betaN=betaN, nGW=nGW, n_over_nGW=(m["n"] / 1e20) / nGW)

print("=" * 70)
print("Zb176：MHD 运行窗口的三个边界（定义式）")
for name, m in res.items():
    print(f"  {name:6s} q_cyl={m['q_cyl']:.2f}  β={m['beta']:.4f}  β_N={m['betaN']:.2f}  "
          f"n_GW={m['nGW']:.3f}e20  n/n_GW={m['n_over_nGW']:.2f}")
print("=" * 70)
print("外部判据（F）：q_95>2（kink）、β_N<~3（Troyon）、n/n_GW<1、Δ'<0（撕裂模稳定）。")
print("库内无 MHD 对象：本表只给边界位置，不给稳定性判定。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
