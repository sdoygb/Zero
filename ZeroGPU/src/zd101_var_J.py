#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd101_var_J.py — A=J：在 L=4 环上算 Var_0(J)=<J^2>-<J>^2，
并核对谱权第零矩 sum_n |<n|J|0>|^2 = Var_0(J)。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd101_var_J.json")

def build(L, t=1.0):
    S = np.zeros((L, L), complex)
    for i in range(L):
        S[i, (i+1) % L] = 1.0
    H = -t*(S + S.T)
    J = -1j*t*(S - S.T)
    return H, J

out = {"meta": {"model": "L=4 周期链，H=-t(S+S^T)，J=-it(S-S^T)", "t": 1.0}, "rows": []}
for L in (4, 6, 8):
    H, J = build(L)
    w, V = np.linalg.eigh(H)
    g = V[:, 0]
    Jg = J @ g
    var = float(np.real(np.vdot(g, Jg*0 + Jg)) - abs(np.vdot(g, Jg))**2) if False else float(
        np.real(np.vdot(Jg, Jg)) - abs(np.vdot(g, Jg))**2)
    # 谱权第零矩：sum_n |<n|J|0>|^2
    mom = float(np.sum(np.abs(V.conj().T @ Jg)**2))
    # 2Δ 以上的权重（用 H 的间隙当 2Δ 的代理）
    gap = float(w[1]-w[0]) if L > 1 else 0.0
    above = float(np.sum([abs(np.vdot(V[:, n], Jg))**2 for n in range(L) if w[n]-w[0] >= gap-1e-9]))
    out["rows"].append({"L": L, "var_J": round(var, 6), "zeroth_moment": round(mom, 6),
                        "ratio_mom_var": round(mom/var, 8) if var else None,
                        "gap": round(gap, 6), "weight_above_gap": round(above, 6),
                        "ratio_above_var": round(above/var, 6) if var else None})
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
