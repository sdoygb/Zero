#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd102_var_n.py — A=n_0（位点密度）：单粒子基态上 Var_0(n_0) 非零，
核对 sum_n|<n|n_0|0>|^2 = Var_0(n_0)。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd102_var_n.json")

def build(L, t=1.0):
    S = np.zeros((L, L), complex)
    for i in range(L):
        S[i, (i+1) % L] = 1.0
    return -t*(S + S.T)

out = {"meta": {"model": "L=4 周期链，H=-t(S+S^T)，A=n_0=|0><0|"}, "rows": []}
for L in (4, 6, 8):
    H = build(L)
    w, V = np.linalg.eigh(H)
    g = V[:, 0]
    n0 = np.zeros((L, L)); n0[0, 0] = 1.0
    n0g = n0 @ g
    var = float(np.real(np.vdot(n0g, n0g)) - abs(np.vdot(g, n0g))**2)
    mom = float(np.sum(np.abs(V.conj().T @ n0g)**2))
    above = float(np.sum([abs(np.vdot(V[:, n], n0g))**2 for n in range(L) if w[n]-w[0] >= (w[1]-w[0])-1e-9]))
    out["rows"].append({"L": L, "var_n0": round(var, 8), "zeroth": round(mom, 8),
                        "ratio": round(mom/var, 8) if var else None,
                        "weight_above_gap": round(above, 8),
                        "ratio_above": round(above/var, 8) if var else None})
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
