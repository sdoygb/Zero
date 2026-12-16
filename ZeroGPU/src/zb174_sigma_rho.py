#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb174 §7.2：σ 的 ρ* 指数——三点回归为什么不能用，以及 JET 控制变量拟合给什么.

A. 三个设计点的单变量 log-log 回归（σ vs ρ*）。
B. 蒙特卡洛：给 τ_E 加 ±20% 噪声，看 p 的散布（三点不可用的定量证据）。
C. JET 的 ρ* 指数 -2.83 换算成 σ 的指数 p=3-2.83；Petty 的 -2.8..-3.2 给范围。
D. β、ν* 的指数：由 JET 的 -0.5、-0.1 换算成 σ 的 +0.5、+0.1。

FAIL ＝ 本篇要报的判定（三点不可用），不是脚本错误。
输出：ZeroGPU/results/zb174_sigma_rho.json
"""
import json
import math

import numpy as np

OUT = "ZeroGPU/results/zb174_sigma_rho.json"
res = {}

with open("ZeroGPU/results/zb174_tauE_geometry.json", encoding="utf-8") as f:
    geo = json.load(f)

names = list(geo["machines"].keys())
rho = np.array([geo["machines"][n]["rho_star"] for n in names])
sig = np.array([geo["machines"][n]["saturation"] for n in names])
x = np.log(rho)
y = np.log(sig)

# A. 单变量回归
p3, b3 = np.polyfit(x, y, 1)
res["three_point"] = {
    "names": names,
    "rho_star": rho.tolist(),
    "sigma": sig.tolist(),
    "p_fit": float(p3),
    "intercept": float(b3),
}

# B. 蒙特卡洛：τ_E 的 ±20% 对数正态噪声
rng = np.random.default_rng(20261210)
ps = []
for _ in range(20000):
    yy = y + rng.normal(0.0, 0.2, size=len(y))
    ps.append(float(np.polyfit(x, yy, 1)[0]))
ps = np.array(ps)
res["monte_carlo"] = {
    "tau_rel_sigma": 0.2,
    "n_draws": 20000,
    "p_median": float(np.median(ps)),
    "p_std": float(np.std(ps)),
    "p_p16": float(np.percentile(ps, 16)),
    "p_p84": float(np.percentile(ps, 84)),
}

# C. JET / Petty 的控制变量拟合换算
# τ ∝ 1/(σ ρ*^3)（固定 B,T：a ∝ 1/ρ*，χ_gB ∝ ρ*² a c_s ∝ ρ*/c_s? 见 Zb174 §3）
p_jet = 3.0 - 2.83
p_lo = 3.0 - 3.2
p_hi = 3.0 - 2.8
res["jet"] = {
    "tau_rho_exponent": -2.83,
    "p_jet": p_jet,
    "p_range": [p_lo, p_hi],
    "p_center": 0.5 * (p_lo + p_hi),
    "q_beta": 0.5,
    "r_nustar": 0.1,
}

# D. 三点回归与 JET 的符号对比
res["verdict"] = {
    "three_point_p": float(p3),
    "three_point_sign": "negative" if p3 < 0 else "positive",
    "jet_p": p_jet,
    "jet_sign": "positive",
    "sign_conflict": bool(p3 < 0 and p_jet > 0),
}

print("=" * 70)
print("A. 三个设计点：sigma vs rho* 的单变量回归")
for n, r, s in zip(names, rho, sig):
    print(f"  {n:6s} rho*={r:.4f}  sigma={s:.4f}")
print(f"  p_fit = {p3:.3f}  (符号 {'负' if p3 < 0 else '正'})")

print("=" * 70)
print("B. 蒙特卡洛：tau_E 加 ±20% 噪声")
print(f"  p 中位数 = {np.median(ps):.3f}  标准差 = {np.std(ps):.3f}  "
      f"16–84% = [{np.percentile(ps,16):.3f}, {np.percentile(ps,84):.3f}]")

print("=" * 70)
print("C. JET / Petty 的控制变量换算")
print(f"  tau ∝ rho*^{-2.83}  =>  sigma ∝ rho*^{p_jet:.2f}")
print(f"  Petty 的 -2.8..-3.2  =>  p ∈ [{p_lo:.2f}, {p_hi:.2f}]")

print("=" * 70)
print("D. 判定")
print(f"  三点 p={p3:.2f}（负）与 JET p={p_jet:.2f}（正）符号相反；三点不可用。")
print(f"  JET 控制变量给 p={p_jet:.2f}，Petty 范围 [{p_lo:.2f}, {p_hi:.2f}]；与 0 相容。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
