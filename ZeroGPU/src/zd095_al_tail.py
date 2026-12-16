#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd095_al_tail.py — Al：把 α²F 在 0.417 meV 以下按 3D Debye 补 ω² 尾，
检验 20–40 K 的缺口是否来自低频谱缺失。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd095_al_tail.json")
E = 1.602176634e-19; M = 9.1093837015e-31; MEV_K = 11.6045
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
r = jarvis["JVASP-816"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
n = 1.81e29; rho0 = 1.2e-10
meas = {10: 1.2e-10, 20: 2.4e-10, 40: 5.0e-10, 77: 1.2e-9, 100: 2.3e-9, 200: 1.0e-8, 300: 2.65e-8}
def gamma(xs, ys, T):
    return float(np.trapezoid(ys/np.expm1(np.maximum(xs*MEV_K/T, 1e-9)), xs))
g2 = (meas[300]-rho0)*n*E*E/(M*gamma(x, y, 300))
# 用前 5 个点的斜率拟合 α²F ~ A ω²，补到 x=0
m = x < 5.0
A = float(np.polyfit(x[m]**2, y[m], 1)[0]) if m.sum() > 3 else 0.0
xt = np.linspace(1e-4, x.min(), 200)
yt = A*xt**2
xf = np.concatenate([xt, x]); yf = np.concatenate([yt, y])
rows = []
for T in sorted(meas):
    base = rho0 + g2*gamma(x, y, T)*M/(n*E*E)
    tail = rho0 + g2*gamma(xf, yf, T)*M/(n*E*E)
    rows.append({"T": T, "base": float(f"{base:.3e}"), "tail": float(f"{tail:.3e}"),
                 "meas": float(f"{meas[T]:.3e}"),
                 "ratio_base": round(float(base/meas[T]),3),
                 "ratio_tail": round(float(tail/meas[T]),3)})
out = {"meta": {"jid": "JVASP-816", "g2": float(f"{g2:.3e}"), "A_low": A,
                "x_min": round(float(x.min()),3)}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
