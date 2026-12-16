#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd109_scan.py — Al 的 α²F：扫描 2Δ（0–40 meV），给出“2Δ 以上谱权占比”曲线。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd109_scan.json")
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
r = jarvis["JVASP-816"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
tot = np.trapezoid(y, x)
rows = []
for d in (0, 1, 2, 4, 6, 8, 10, 15, 20, 25, 30, 35, 40):
    m = x >= d
    above = np.trapezoid(y[m], x[m]) if m.sum() > 1 else 0.0
    rows.append({"twoDelta_meV": d, "frac_above": round(float(above/tot),4)})
out = {"meta": {"jid": "JVASP-816", "tot": round(float(tot),6)}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
