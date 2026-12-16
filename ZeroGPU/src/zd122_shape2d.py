#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd122_shape2d.py — 缺口④：二维表 f(2Δ/ω_max, ω_log/ω_max)。
对 JARVIS 的 1058 条 α²F，逐条算：ω_max、ω_log、∫_{2Δ}α²F/∫α²F（2Δ=3.52Tc，Tc 缺省用 1 K 的标度）。
输出二维表：横轴 2Δ/ω_max，纵轴 ω_log/ω_max。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd122_shape2d.json")
MEV_K = 11.6045
jarvis = json.load(open(os.path.join(ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))

rows = []
for r in jarvis:
    x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
    if x.size < 4 or x.max() <= 0 or np.trapezoid(y, x) <= 0: continue
    tot = np.trapezoid(y, x)
    wmax = float(x.max()); wlog = float(np.exp(np.trapezoid(y*np.log(np.maximum(x,1e-6)), x)/tot)) if tot else 0
    # 2Δ 用 3.52*Tc；Tc 用 1 K（缺省）——本表是形状分类，不是绝对
    twoD = 3.52*1.0/MEV_K
    m = x >= twoD
    above = np.trapezoid(y[m], x[m]) if m.sum() > 1 else 0.0
    rows.append({"jid": r["jid"], "wmax": float(wmax), "wlog": wlog,
                 "ratio2D": float(twoD/wmax), "frac": float(above/tot)})
arr = np.array([[r["ratio2D"], r["wlog"], r["frac"]] for r in rows])
out = {"meta": {"n": len(rows),
                "ratio2D_range": [round(float(arr[:,0].min()),4), round(float(arr[:,0].max()),4)],
                "wlog_over_wmax": [round(float((arr[:,1]/np.array([r["wmax"] for r in rows])).min()),4),
                                   round(float((arr[:,1]/np.array([r["wmax"] for r in rows])).max()),4)],
                "frac_range": [round(float(arr[:,2].min()),4), round(float(arr[:,2].max()),4)],
                "note": "2Δ=3.52×1K；形状分类用"}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
