#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd093_rho_ee_cut.py — Al：电子-电子项加截断 ρ_ee=AT²/(1+(T/T0)²)，T0=34 K，
用 40 K 定 A，看 10–300 K 是否平滑且对上。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd093_rho_ee_cut.json")
E = 1.602176634e-19; M = 9.1093837015e-31; MEV_K = 11.6045
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
r = jarvis["JVASP-816"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
def gamma(T):
    return float(np.trapezoid(y/np.expm1(np.maximum(x*MEV_K/T, 1e-9)), x))
n = 1.81e29; rho0 = 1.2e-10; T0 = 34.0
meas = {10: 1.2e-10, 20: 2.4e-10, 40: 5.0e-10, 77: 1.2e-9, 100: 2.3e-9, 200: 1.0e-8, 300: 2.65e-8}
g2 = (meas[300]-rho0)*n*E*E/(M*gamma(300))
base40 = rho0 + g2*gamma(40)*M/(n*E*E)
A = (meas[40]-base40)/(40.0**2/(1+(40.0/T0)**2))
rows = []
for T in sorted(meas):
    model = rho0 + g2*gamma(T)*M/(n*E*E) + A*T*T/(1+(T/T0)**2)
    rows.append({"T": T, "model": float(f"{model:.3e}"), "meas": float(f"{meas[T]:.3e}"),
                 "ratio": round(float(model/meas[T]),3)})
out = {"meta": {"jid": "JVASP-816", "g2": float(f"{g2:.3e}"), "rho0": rho0,
                "A": float(f"{A:.3e}"), "T0": T0}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
