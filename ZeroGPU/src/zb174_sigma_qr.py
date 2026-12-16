#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb174 §7.3：q 的两种口径——回归偏导 vs 专用 β 扫描.

JET 的回归拟合给 beta^{-0.5}（与其他参数相关），但 JET/DIII-D 的专用 β 扫描给
beta^{-0.05} / beta^{+0.03}（EFDA-JET-PR(03)59）。σ ∝ β^q：
  · 用回归值 q=0.5：σ 在 β=0.016–0.027 上变 6–8 倍；
  · 用扫描值 q=0.05：σ 只变 ~20%。
本脚本同时算两种，说明"绝对值只能作量级"的根因是回归口径，不是物理。
输出：ZeroGPU/results/zb174_sigma_qr.json
"""
import json
import math

OUT = "ZeroGPU/results/zb174_sigma_qr.json"
mu0 = 4.0 * math.pi * 1e-7
e = 1.602176634e-19

machines = {
    "ITER": dict(n=1.0e20, T=8.8, B=5.3),
    "SPARC": dict(n=3.0e20, T=10.0, B=12.2),
    "DEMO": dict(n=1.0e20, T=12.0, B=6.0),
}

res = {"machines": {}, "q_regression": {}, "q_scan": {}, "r_sensitivity": {}, "verdict": {}}
for name, m in machines.items():
    p = 2.0 * m["n"] * m["T"] * 1e3 * e
    beta = 2.0 * mu0 * p / m["B"] ** 2
    res["machines"][name] = dict(n=m["n"], T_keV=m["T"], B=m["B"], beta=beta)

for name, m in res["machines"].items():
    b = m["beta"]
    # 回归口径 q=0.5（JET 多元拟合），q 变到 0 或 1
    res["q_regression"][name] = dict(
        beta=b,
        factor_q0=b ** -0.5,
        factor_q1=b ** 0.5,
        range=(b ** -0.5) / (b ** 0.5),
    )
    # 专用扫描口径 q=0.05（JET）/ -0.03（DIII-D）
    res["q_scan"][name] = dict(
        beta=b,
        factor_q005=b ** 0.05,
        factor_qm003=b ** -0.03,
        max_deviation=max(abs(b ** 0.05 - 1.0), abs(b ** -0.03 - 1.0)),
    )

res["r_sensitivity"] = dict(
    nu_double_factor_r01=2.0 ** 0.1,
    r_range=[0.0, 0.3],
    factor_at_r03=2.0 ** 0.3,
)

res["verdict"] = {
    "regression_range_factor": [res["q_regression"][n]["range"] for n in res["q_regression"]],
    "scan_max_deviation": [res["q_scan"][n]["max_deviation"] for n in res["q_scan"]],
    "root_cause": "q=0.5 是回归偏导；专用 β 扫描给 ~0.05。绝对值的不确定度主要来自回归口径，不是物理。",
}

print("=" * 70)
print("β（总压，4 μ0 nT/B²）")
for name, m in res["machines"].items():
    print(f"  {name:6s} β = {m['beta']:.4f}")

print("=" * 70)
print("回归口径 q=0.5：q 从 0.5 变到 0 或 1 的 σ 因子")
for name, m in res["q_regression"].items():
    print(f"  {name:6s} q=0: ×{m['factor_q0']:.2f}   q=1: ×{m['factor_q1']:.2f}   "
          f"范围 {m['range']:.1f}")

print("=" * 70)
print("专用扫描口径 q=0.05（JET）/ -0.03（DIII-D）")
for name, m in res["q_scan"].items():
    print(f"  {name:6s} q=0.05: ×{m['factor_q005']:.3f}   q=-0.03: ×{m['factor_qm003']:.3f}   "
          f"最大偏离 {m['max_deviation']*100:.1f}%")

print("=" * 70)
print("r（ν* 翻倍）")
print(f"  r=0.1: ×{res['r_sensitivity']['nu_double_factor_r01']:.3f}   r=0.3: ×{res['r_sensitivity']['factor_at_r03']:.3f}")

print("=" * 70)
print("判定：q 的回归口径给 6–8 倍；专用 β 扫描给 ~20%。σ 的 β 依赖可忽略。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
