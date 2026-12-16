#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd089_al_interp.py — Al：把 50 点 α²F 线性插值到细网格，重算 Γ(T)，
看 20–40 K 交叉区的比值是否改善（区分采样误差与公式误差）。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd089_al_interp.json")
E = 1.602176634e-19; M = 9.1093837015e-31; MEV_K = 11.6045
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
r = jarvis["JVASP-816"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
xf = np.linspace(x.min(), x.max(), 2000)
yf = np.interp(xf, x, y)
def gamma(T, xs, ys):
    return float(np.trapezoid(ys/np.expm1(np.maximum(xs*MEV_K/T, 1e-9)), xs))
n = 1.81e29; rho0 = 1.2e-10
meas = {10: 1.2e-10, 20: 2.4e-10, 40: 5.0e-10, 77: 1.2e-9, 100: 2.3e-9, 200: 1.0e-8, 300: 2.65e-8}
g2 = (meas[300]-rho0)*n*E*E/(M*gamma(300, x, y))
rows = []
for T in sorted(meas):
    m = rho0 + g2*gamma(T, xf, yf)*M/(n*E*E)
    rows.append({"T": T, "model": float(f"{m:.3e}"), "meas": float(f"{meas[T]:.3e}"),
                 "ratio": round(float(m/meas[T]),3)})
out = {"meta": {"jid": "JVASP-816", "g2": float(f"{g2:.3e}"),
                "interp": "linear, 2000 points"}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
