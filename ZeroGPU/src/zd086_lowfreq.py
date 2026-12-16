#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd086_lowfreq.py — Al/Pb/Nb 的 α²F 低频权重（ω<10 meV 对 λ 的贡献），
检验 Pb/Nb 低温被高估是否来自低频谱权。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd086_lowfreq.json")
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
MAT = {"Al": "JVASP-816", "Pb": "JVASP-961", "Nb": "JVASP-934"}

out = {}
for name, jid in MAT.items():
    r = jarvis[jid]
    x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
    lam_tot = 2*np.trapezoid(y/x, x)
    m = x < 10.0
    lam_low = 2*np.trapezoid(y[m]/x[m], x[m]) if m.sum() > 1 else 0.0
    out[name] = {"jid": jid, "wlog": round(float(r.get("wlog") or 0),1),
                 "lam_total": round(float(lam_tot),3),
                 "lam_low10": round(float(lam_low),4),
                 "frac_low10": round(float(lam_low/lam_tot),3) if lam_tot else None,
                 "x_max_meV": round(float(x.max()),1)}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
