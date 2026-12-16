#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd108_al_frac.py — Al 的 α²F：算 2Δ=3.52 Tc（Tc=1.2 K）以上的谱权占比，
与 zd107 的 0.035–0.130 对比。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd108_al_frac.json")
MEV_K = 11.6045
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
r = jarvis["JVASP-816"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
Tc = 1.2
twoDelta_meV = 3.52*Tc/MEV_K
tot = np.trapezoid(y, x)
above = np.trapezoid(y[x >= twoDelta_meV], x[x >= twoDelta_meV]) if (x >= twoDelta_meV).sum() > 1 else 0.0
out = {"meta": {"jid": "JVASP-816", "Tc_K": Tc, "twoDelta_meV": round(float(twoDelta_meV),4),
                "note": "Al: 2Δ=3.52Tc；占比=∫_{2Δ}α²F/∫α²F"},
       "tot": round(float(tot),6), "above": round(float(above),6),
       "frac_above": round(float(above/tot),4) if tot else None,
       "compare_zd107": "0.035–0.130"}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
