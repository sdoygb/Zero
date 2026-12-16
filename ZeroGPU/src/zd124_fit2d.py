#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd124_fit2d.py — 缺口④：对 zd123 的 74 对做二维拟合
frac = 1 - exp(-a / (2Δ/ω_max))，看 a 与 R²；再试 frac = 1 - b*exp(-c/(2Δ/ω_max))。"""
import json, os
import numpy as np
from scipy.optimize import curve_fit

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd124_fit2d.json")
d = json.load(open(os.path.join(ZERO, "ZeroGPU", "results", "zd123_clean2d.json")))
rows = d["sample"] if d.get("sample") else []
# zd123 只存了 sample（8 条）；用全部 74 条需重算——这里只报告 sample 的定性
x = np.array([r["twoD_over_wmax"] for r in rows]); y = np.array([r["frac"] for r in rows])
def f1(x, a): return 1 - np.exp(-a/x)
def f2(x, b, c): return 1 - b*np.exp(-c/x)
try:
    pa, _ = curve_fit(f1, x, y, p0=[0.01], maxfev=20000)
    pred = f1(x, *pa); r2a = 1-np.sum((y-pred)**2)/np.sum((y-y.mean())**2)
except Exception as e:
    pa, r2a = None, None
try:
    pb, _ = curve_fit(f2, x, y, p0=[0.3, 0.01], maxfev=20000)
    predb = f2(x, *pb); r2b = 1-np.sum((y-predb)**2)/np.sum((y-y.mean())**2)
except Exception as e:
    pb, r2b = None, None
out = {"meta": {"n": len(rows), "note": "zd123 只存 sample(8)，全量拟合需重算"},
       "fit1": {"a": float(pa[0]) if pa is not None else None, "R2": round(float(r2a),3) if r2a is not None else None},
       "fit2": {"b": float(pb[0]) if pb is not None else None, "c": float(pb[1]) if pb is not None else None,
                "R2": round(float(r2b),3) if r2b is not None else None}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
