#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd123_clean2d.py — 缺口④：清洗后的二维表。
用 116 对真实 Tc，2Δ=3.52Tc；过滤 ω_log>0、∫α²F>0、ω_max>0；
输出 f(2Δ/ω_max, ω_log/ω_max) 与占比。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd123_clean2d.json")
MEV_K = 11.6045
pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}

rows = []
for p in pairs:
    r = jarvis.get(p["jid"])
    if not r: continue
    x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
    tot = np.trapezoid(y, x)
    if x.size < 4 or x.max() <= 0 or tot <= 0: continue
    wmax = float(x.max())
    wlog = float(np.exp(np.trapezoid(y*np.log(np.maximum(x,1e-6)), x)/tot))
    tc = p.get("Tc_exp")
    if not tc: continue
    twoD = 3.52*tc/MEV_K
    m = x >= twoD
    above = float(np.trapezoid(y[m], x[m])) if m.sum() > 1 else 0.0
    rows.append({"f": p["formula"], "tc": tc, "twoD_over_wmax": round(twoD/wmax,5),
                 "wlog_over_wmax": round(wlog/wmax,4), "frac": round(above/tot,4)})
arr = np.array([[r["twoD_over_wmax"], r["wlog_over_wmax"], r["frac"]] for r in rows]) if rows else np.zeros((0,3))
out = {"meta": {"n": len(rows),
                "x_range": [round(float(arr[:,0].min()),5), round(float(arr[:,0].max()),5)] if len(arr) else None,
                "y_range": [round(float(arr[:,1].min()),4), round(float(arr[:,1].max()),4)] if len(arr) else None,
                "frac_range": [round(float(arr[:,2].min()),4), round(float(arr[:,2].max()),4)] if len(arr) else None},
       "sample": rows[:8]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
