#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd128_two_delta.py — 缺口⑦：强耦合修正 2Δ/Tc。
Marsiglio 近似：2Δ/Tc = 3.53[1+12.5(Tc/ω_log)²ln(ω_log/2Tc)]，
逐材料算 2Δ/Tc，与 BCS 的 3.53 对比。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd128_two_delta.json")
pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
MEV_K = 11.6045
rows = []
for p in pairs:
    tc = p.get("Tc_exp"); wl = p.get("wlog")
    if not tc or not wl or wl <= 0: continue
    wl_K = wl  # JARVIS 的 wlog 单位是 K（Allen-Dynes 核验：中位比 0.942）
    r = tc/wl_K
    corr = 3.53*(1 + 12.5*r*r*np.log(max(wl_K/(2*tc), 1.0)))
    rows.append({"f": p["formula"], "tc": round(float(tc),2), "wlog_K": round(float(wl_K),1),
                 "ratio_tc_wlog": round(float(r),4), "twoDelta_over_Tc": round(float(corr),3)})
arr = np.array([r["twoDelta_over_Tc"] for r in rows])
out = {"meta": {"n": len(rows), "median": round(float(np.median(arr)),3),
                "range": [round(float(arr.min()),3), round(float(arr.max()),3)],
                "bcs": 3.53, "note": "Marsiglio 强耦合修正"},
       "sample": rows[:6]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
