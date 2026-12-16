#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd092_two_region.py — Al：分温区（T<50：ρ0+AT²；T≥50：ρ0+g²Γ），
看两段在 50 K 附近是否连续、各自温区是否对上。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd092_two_region.json")
E = 1.602176634e-19; M = 9.1093837015e-31; MEV_K = 11.6045
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
r = jarvis["JVASP-816"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
def gamma(T):
    return float(np.trapezoid(y/np.expm1(np.maximum(x*MEV_K/T, 1e-9)), x))
n = 1.81e29; rho0 = 1.2e-10
meas = {10: 1.2e-10, 20: 2.4e-10, 40: 5.0e-10, 77: 1.2e-9, 100: 2.3e-9, 200: 1.0e-8, 300: 2.65e-8}
g2 = (meas[300]-rho0)*n*E*E/(M*gamma(300))
# 低温段：用 40 K 定 A
base40 = rho0 + g2*gamma(40)*M/(n*E*E)
A = (meas[40]-base40)/(40.0**2)
rows = []
for T in sorted(meas):
    if T < 50:
        model = rho0 + A*T*T
        tag = "low"
    else:
        model = rho0 + g2*gamma(T)*M/(n*E*E)
        tag = "high"
    rows.append({"T": T, "tag": tag, "model": float(f"{model:.3e}"),
                 "meas": float(f"{meas[T]:.3e}"), "ratio": round(float(model/meas[T]),3)})
# 50 K 处的两段值
low50 = rho0 + A*50*50
high50 = rho0 + g2*gamma(50)*M/(n*E*E)
out = {"meta": {"jid": "JVASP-816", "g2": float(f"{g2:.3e}"), "rho0": rho0,
                "A_ee": float(f"{A:.3e}"), "low50": float(f"{low50:.3e}"),
                "high50": float(f"{high50:.3e}")}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
