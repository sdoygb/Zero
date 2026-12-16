#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd110_align.py — 把 zd107（单粒子开边界，2Δ=2×能隙）的占比
放到 zd109（Al 的 α²F，横轴 2Δ）的同一条“占比 vs 2Δ/ω_max”曲线上。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd110_align.json")

def build(L, t=1.0):
    H = np.zeros((L, L), complex); S = np.zeros((L, L), complex)
    for i in range(L-1):
        H[i, i+1] = H[i+1, i] = -t; S[i, i+1] = 1.0
    return H, -1j*t*(S - S.T)

rows = []
for L in (4, 6, 8):
    H, J = build(L); w, V = np.linalg.eigh(H)
    g = V[:, 0]; Jg = J @ g
    A2 = float(np.real(np.vdot(Jg, Jg)))
    weights = [abs(np.vdot(V[:, n], Jg))**2 for n in range(L)]
    gap = w[1]-w[0]; wmax = w[-1]-w[0]
    above = sum(weights[n] for n in range(L) if w[n]-w[0] >= 2*gap-1e-9)
    rows.append({"L": L, "twoDelta_over_wmax": round(float(2*gap/wmax),4),
                 "frac_above": round(float(above/A2),6)})
# Al 的 zd109 曲线归一化：横轴 2Δ/ω_max（ω_max=41.24 meV）
al = json.load(open(os.path.join(ZERO, "ZeroGPU", "results", "zd109_scan.json")))
wmax_al = 41.238
rows_al = [{"twoDelta_over_wmax": round(d["twoDelta_meV"]/wmax_al,4),
            "frac_above": d["frac_above"]} for d in al["rows"]]
out = {"meta": {"note": "单粒子 2Δ=2×能隙；Al 的 2Δ 直接给；横轴都归一化到 ω_max"},
       "single_particle": rows, "al": rows_al}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
