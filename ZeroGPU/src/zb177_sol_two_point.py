#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb177：SOL 两点模型——上游温度到靶板温度，以及靶板热流的倾斜角因子.

只用外部两点模型（F）：
  传导限制  T_u^{7/2} - T_t^{7/2} = (7/2) q_par L / kappa0
  靶板热流  q_t = q_par * sin(theta)
参数：kappa0=2000 W/(m K^{7/2})（Spitzer）、L=50 m、q_par=1.284 GW/m^2（ITER，lambda_q=2mm）。
输出：ZeroGPU/results/zb177_sol_two_point.json
"""
import json
import math

OUT = "ZeroGPU/results/zb177_sol_two_point.json"
kappa0 = 2000.0  # W/(m K^{7/2})
L = 50.0        # m
q_par = 1.284e9  # W/m^2

C = 3.5 * q_par * L / kappa0  # K^{7/2}

rows = []
for Tu in (150.0, 200.0, 250.0, 300.0, 400.0):
    x = Tu ** 3.5 - C
    if x <= 0:
        rows.append(dict(Tu_eV=Tu, Tt_eV=None, note="conduction limit exceeded (detached/sheathed)"))
    else:
        rows.append(dict(Tu_eV=Tu, Tt_eV=x ** (2.0 / 7.0), note="attached"))

angles = []
for deg in (0.5, 1.0, 2.0, 3.0):
    qt = q_par * math.sin(math.radians(deg))
    angles.append(dict(theta_deg=deg, q_target_MWm2=qt / 1e6))

res = {
    "C_K_3p5": C,
    "rows": rows,
    "angles": angles,
    "criterion": "T_t < 5 eV (detached), q_target < 10 MW/m^2 (steady)",
    "status": "two-point model = F; kappa0, L, gamma are external",
}

print("=" * 66)
print("Zb177：SOL 两点模型（传导限制）")
print(f"  C = (7/2) q L / kappa0 = {C:.3e} K^(7/2)")
for r in rows:
    if r["Tt_eV"] is None:
        print(f"  T_u={r['Tu_eV']:5.0f} eV -> T_t: no solution ({r['note']})")
    else:
        print(f"  T_u={r['Tu_eV']:5.0f} eV -> T_t={r['Tt_eV']:6.1f} eV")

print("=" * 66)
print("靶板热流：q_t = q_par sin(theta)")
for a in angles:
    print(f"  theta={a['theta_deg']:.1f} deg -> q_t={a['q_target_MWm2']:.1f} MW/m^2")

print("=" * 66)
print("判据（F）：T_t<5 eV（脱靶）、q_target<10 MW/m^2（稳态）。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
