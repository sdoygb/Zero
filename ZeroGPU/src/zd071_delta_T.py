#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd071_delta_T.py — 用 74 对的 (λ, ω_log) 解 BCS 能隙方程，算 η=1/3 点
（tanh(Δ/2T)=1/3）相对实测 Tc 的位置 T/Tc，看 5% 宽度是否稳定。"""
import json, os, statistics
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd071_delta_T.json")
pairs = json.load(open(os.path.join(ZERO, "_staging", "实验Tc_匹配.json")))["pairs"]

def I(D, T, wD):
    xi = np.linspace(1e-6, wD, 400)
    return np.trapezoid(np.tanh(np.sqrt(xi**2 + D**2)/(2*T))/np.sqrt(xi**2 + D**2), xi)

def delta(T, lam, wD):
    # solve 1 = lam * I(D,T): I decreases with D, so bisection on D
    lo, hi = 1e-12, wD
    f = lambda D: lam*I(D, T, wD) - 1.0
    if f(lo) < 0: return 0.0
    if f(hi) > 0: return hi
    for _ in range(60):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)

recs = []
for p in pairs:
    lam = p["lam"]; wD = p["wlog"]; Tc = p["Tc_exp"]
    if not (lam > 0 and wD > 0 and Tc > 0): continue
    # find T where Delta(T)/(2T)=atanh(1/3)
    target = np.arctanh(1/3)
    lo, hi = 0.2*Tc, 1.0*Tc
    f = lambda T: delta(T, lam, wD)/(2*T) - target if delta(T, lam, wD) > 0 else -1
    # bracket
    if f(lo) < 0: continue
    if f(hi) > 0: hi = 1.5*Tc
    for _ in range(60):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    T13 = 0.5*(lo+hi)
    recs.append({"f": p["formula"], "lam": lam, "Tc": Tc, "wlog": wD,
                 "T13": round(T13,4), "ratio": round(T13/Tc,4)})
vals = np.array([r["ratio"] for r in recs])
out = {"meta": {"n": len(recs), "median": round(float(np.median(vals)),4),
                "iqr": [round(float(x),4) for x in np.percentile(vals,[25,75])],
                "range": [round(float(vals.min()),4), round(float(vals.max()),4)],
                "note": "BCS 能隙方程；η=1/3 点 T13/Tc；mean-field 0.9515"},
       "worst": sorted(recs, key=lambda z: abs(z["ratio"]-0.9515))[-8:],
       "closest": sorted(recs, key=lambda z: abs(z["ratio"]-0.9515))[:8]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
