#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd087_al_fullT.py — Al 全温度（10–300 K）用 ρ0 + g²Γ(T) 闭合，
300 K 锚定 g²，ρ0=1e-10，逐 T 与实测比。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd087_al_fullT.json")
E = 1.602176634e-19; M = 9.1093837015e-31; MEV_K = 11.6045
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
r = jarvis["JVASP-816"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
def gamma(T):
    return float(np.trapezoid(y/np.expm1(np.maximum(x*MEV_K/T, 1e-9)), x))
n = 1.81e29; rho0 = 1.0e-10
meas = {10: 1.2e-10, 20: 2.4e-10, 40: 5.0e-10, 77: 1.2e-9, 100: 2.3e-9, 200: 1.0e-8, 300: 2.65e-8}
g2 = (meas[300]-rho0)*n*E*E/(M*gamma(300))
rows = []
for T in sorted(meas):
    model = rho0 + g2*gamma(T)*M/(n*E*E)
    rows.append({"T": T, "model": float(f"{model:.3e}"), "meas": float(f"{meas[T]:.3e}"),
                 "ratio": round(float(model/meas[T]),3)})
out = {"meta": {"jid": "JVASP-816", "g2": float(f"{g2:.3e}"), "rho0": rho0},
       "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
