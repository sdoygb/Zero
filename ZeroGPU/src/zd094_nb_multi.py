#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd094_nb_multi.py — Nb：谱完整但 ρ(T) 偏差 3.5 倍，检验是否多带（用两个
不同 ω 区间的谱权当两带权重，按 n_i 加权），对比单带结果。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd094_nb_multi.json")
E = 1.602176634e-19; M = 9.1093837015e-31; MEV_K = 11.6045
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
r = jarvis["JVASP-934"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
def gamma(T, xs, ys):
    return float(np.trapezoid(ys/np.expm1(np.maximum(xs*MEV_K/T, 1e-9)), xs))
n = 5.55e28; rho0 = 5.0e-10
meas = {10: 2.0e-10, 20: 5.0e-10, 40: 1.2e-9, 77: 3.0e-9, 100: 6.0e-9,
        200: 2.5e-8, 300: 1.5e-7}
g2 = (meas[300]-rho0)*n*E*E/(M*gamma(300, x, y))
rows_single = []
for T in sorted(meas):
    m = rho0 + g2*gamma(T, x, y)*M/(n*E*E)
    rows_single.append({"T": T, "single": float(f"{m:.3e}"), "meas": float(f"{meas[T]:.3e}"),
                        "ratio": round(float(m/meas[T]),3)})
# 双带：把 α²F 按 ω 分两段（低/高），各带 n/2
mid = 15.0
mlo = x < mid; mhi = ~mlo
g2a = (meas[300]-rho0)*n*E*E/(M*(gamma(300, x[mlo], y[mlo])+gamma(300, x[mhi], y[mhi])))
rows_two = []
for T in sorted(meas):
    m = rho0 + g2a*(gamma(T, x[mlo], y[mlo])+gamma(T, x[mhi], y[mhi]))*M/(n*E*E)
    rows_two.append({"T": T, "two": float(f"{m:.3e}"), "meas": float(f"{meas[T]:.3e}"),
                     "ratio": round(float(m/meas[T]),3)})
out = {"meta": {"jid": "JVASP-934", "g2": float(f"{g2:.3e}"), "n": n,
                "note": "双带仅按 ω 分段，非真实多带"}, "single": rows_single, "two": rows_two}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
