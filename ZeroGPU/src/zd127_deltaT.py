#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd127_deltaT.py — 缺口⑦：BCS 能隙方程数值解 Δ(T)，给出 2Δ(0)/Tc 与 Δ(T) 形状。
与强耦合（2Δ/Tc 可到 4–5）的边界对照。"""
import json, os
import numpy as np
from scipy.optimize import brentq

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd127_deltaT.json")
# 无量纲：以 ωD=1，N0V=0.3（弱耦合）
N0V = 0.3; wD = 1.0
def gap_eq(D, T):
    if D <= 0: return 1.0
    e = np.linspace(1e-6, wD, 4001)
    integ = np.tanh(np.sqrt(e**2+D**2)/(2*T))/np.sqrt(e**2+D**2)
    return 1 - N0V*np.trapezoid(integ, e)

rows = []
for T in (0.001, 0.1, 0.3, 0.5, 0.8, 0.9, 0.95):
    try:
        D = brentq(lambda d: gap_eq(d, T), 1e-4, 2.0)
        rows.append({"T": T, "Delta": round(float(D),4), "twoDelta_over_T": round(float(2*D/T),2)})
    except Exception:
        rows.append({"T": T, "Delta": None})
# Tc：Δ→0 的极限
Tc = 1.13*wD*np.exp(-1/N0V)  # BCS 解析式
out = {"meta": {"N0V": N0V, "wD": wD, "Tc": round(float(Tc),4),
                "twoDelta0_over_Tc": round(float(2*rows[0]["Delta"]/Tc),3) if rows[0]["Delta"] else None},
       "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
