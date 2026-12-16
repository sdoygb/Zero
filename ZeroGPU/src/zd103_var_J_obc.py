#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd103_var_J_obc.py — A=J（键电流，开边界链）：单粒子基态上 <J^2> 非零，
核对 int S_J = <J^2>，并算 Var_0(J)=<J^2>-<J>^2。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd103_var_J_obc.json")

def build(L, t=1.0):
    H = np.zeros((L, L), complex)
    for i in range(L-1):
        H[i, i+1] = H[i+1, i] = -t
    S = np.zeros((L, L), complex)
    for i in range(L-1):
        S[i, i+1] = 1.0
    J = -1j*t*(S - S.T)   # 键电流（开边界）
    return H, J

out = {"meta": {"model": "L 开边界链，A=J（键电流）"}, "rows": []}
for L in (4, 6, 8):
    H, J = build(L)
    w, V = np.linalg.eigh(H)
    g = V[:, 0]
    Jg = J @ g
    A2 = float(np.real(np.vdot(Jg, Jg)))
    var = A2 - abs(np.vdot(g, Jg))**2
    mom = float(np.sum(np.abs(V.conj().T @ Jg)**2))
    above = float(np.sum([abs(np.vdot(V[:, n], Jg))**2 for n in range(L) if w[n]-w[0] >= (w[1]-w[0])-1e-9]))
    out["rows"].append({"L": L, "A2": round(A2, 8), "var_J": round(var, 8),
                        "intS": round(mom, 8), "ratio_intS_A2": round(mom/A2, 8) if A2 else None,
                        "weight_above_gap": round(above, 8),
                        "ratio_above_A2": round(above/A2, 6) if A2 else None})
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
