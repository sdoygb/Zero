#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd072_tc_bcs.py — 模型内自检：用同一 (λ, ω_log) 解 BCS 的 Tc_bcs，
再解 η=1/3 点，T13/Tc_bcs 应回到 BCS 普适值 0.9515。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd072_tc_bcs.json")
pairs = json.load(open(os.path.join(ZERO, "_staging", "实验Tc_匹配.json")))["pairs"]

def I(D, T, wD):
    xi = np.linspace(1e-6, wD, 400)
    return np.trapezoid(np.tanh(np.sqrt(xi**2 + D**2)/(2*T))/np.sqrt(xi**2 + D**2), xi)

def delta(T, lam, wD):
    lo, hi = 1e-12, wD
    f = lambda D: lam*I(D, T, wD) - 1.0
    if f(lo) < 0: return 0.0
    if f(hi) > 0: return hi
    for _ in range(60):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)

def Tc_bcs(lam, wD):
    # 1 = lam*I(0,T): solve on log T
    def f(T): return lam*I(0.0, T, wD) - 1.0
    lo, hi = 1e-3, 10*wD
    for _ in range(80):
        mid = np.sqrt(lo*hi)
        if f(mid) > 0: hi = mid
        else: lo = mid
    return np.sqrt(lo*hi)

recs = []
for p in pairs:
    lam = p["lam"]; wD = p["wlog"]
    if not (lam > 0 and wD > 0): continue
    tc = Tc_bcs(lam, wD)
    target = np.arctanh(1/3)
    lo, hi = 0.2*tc, 1.2*tc
    f = lambda T: delta(T, lam, wD)/(2*T) - target if delta(T, lam, wD) > 0 else -1
    if f(lo) < 0: continue
    if f(hi) > 0: hi = 2.0*tc
    for _ in range(70):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    T13 = 0.5*(lo+hi)
    recs.append({"f": p["formula"], "lam": lam, "wlog": wD, "Tc_bcs": round(tc,4),
                 "T13": round(T13,4), "ratio": round(T13/tc,4)})
vals = np.array([r["ratio"] for r in recs])
out = {"meta": {"n": len(recs), "median": round(float(np.median(vals)),4),
                "iqr": [round(float(x),4) for x in np.percentile(vals,[25,75])],
                "range": [round(float(vals.min()),4), round(float(vals.max()),4)],
                "note": "同一 (λ,ω_log) 的 BCS Tc 与 η=1/3 点；理论 0.9515"},
       "sample": recs[:6]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
