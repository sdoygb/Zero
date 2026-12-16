#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd074_tau13_lambda.py — T13/Tc 随 λ 的漂移曲线（BCS 能隙方程，同一 λ/ω_D）。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd074_tau13_lambda.json")
pairs = json.load(open(os.path.join(ZERO, "_staging", "实验Tc_匹配.json")))["pairs"]
WD = 100.0

def I(D, T, wD):
    xi = np.linspace(1e-8, wD, 600)
    return np.trapezoid(np.tanh(np.sqrt(xi**2 + D**2)/(2*T))/np.sqrt(xi**2 + D**2), xi)

def delta(T, lam, wD):
    lo, hi = 1e-15, wD
    f = lambda D: lam*I(D, T, wD) - 1.0
    if f(lo) < 0: return 0.0
    for _ in range(80):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)

def Tc_bcs(lam, wD):
    T0 = 1.13*wD*np.exp(-1.0/lam)
    lo, hi = 0.3*T0, 10.0*T0
    f = lambda T: lam*I(0.0, T, wD) - 1.0
    for _ in range(80):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)

def tau13(lam, wD):
    tc = Tc_bcs(lam, wD)
    tgt = np.arctanh(1/3)
    lo, hi = 0.2*tc, 0.999*tc
    f = lambda T: delta(T, lam, wD)/(2*T) - tgt
    for _ in range(70):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)/tc

grid = [0.3,0.5,0.8,1.0,1.5,2.0,3.0,5.0,8.0,10.0]
curve = [{"lam": l, "tau13": round(tau13(l, WD),4)} for l in grid]
lam_counts = {}
for p in pairs:
    l = p["lam"]
    b = min(grid, key=lambda g: abs(g-l))
    lam_counts[b] = lam_counts.get(b, 0) + 1
out = {"meta": {"wD": WD, "note": "BCS 能隙方程；T13/Tc vs λ"},
       "curve": curve, "jarvis_lam_bins": lam_counts}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
