#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb175：漂移波湍流饱和的临界梯度唯象式（形式 C、参数 F）.

sigma = sigma0 + c * max(R/L_T - (R/L_T)_c, 0)
只用 Zb174 反解的 sigma 量级（ITER 0.025、JET 0.02）作平台值示例；
c 与阈值是外部参数（F），本脚本不拟合它们。
输出：ZeroGPU/results/zb175_drift_wave.json
"""
import json

OUT = "ZeroGPU/results/zb175_drift_wave.json"

# 平台值：Zb174 的 sigma 量级（ITER 0.025）；JET 的 core 近 gyroBohm 给 ~0.02
sigma0 = 0.025
# 外部临界梯度（JET/多装置，R/L_T ~ 4–8）
RLT_c = 4.0
# 示例斜率（F；只用来展示分段式，不是拟合值）
c = 0.005

rows = []
for rlt in (4.0, 5.0, 6.0, 8.0, 10.0):
    sigma = sigma0 + c * max(rlt - RLT_c, 0.0)
    rows.append(dict(R_over_LT=rlt, sigma=sigma, regime="plateau" if rlt <= RLT_c else "linear"))

res = {
    "form": "sigma = sigma0 + c*max(R/L_T - RLT_c, 0)",
    "sigma0": sigma0,
    "RLT_c": RLT_c,
    "c_example": c,
    "rows": rows,
    "status": "form=C, sigma0/RLT_c/c=F",
}

print("=" * 60)
print("Zb175 临界梯度唯象式（示例参数）")
print(f"  sigma0 = {sigma0}  (R/L_T)_c = {RLT_c}  c = {c}")
for r in rows:
    print(f"  R/L_T={r['R_over_LT']:4.1f}  sigma={r['sigma']:.4f}  [{r['regime']}]")
print("=" * 60)
print("档位：形式 C；sigma0、阈值、斜率 F。不预言三者。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
