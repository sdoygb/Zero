#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd105_var_J_flux.py — L=4 环加 AB 磁通 phi，基态带持续电流 <J>≠0，
检验 Var_0(J)=<J^2>-<J>^2 与桥公式。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd105_var_J_flux.json")

def build(L, phi, t=1.0):
    H = np.zeros((L, L), complex)
    S = np.zeros((L, L), complex)
    for i in range(L):
        j = (i+1) % L
        ph = np.exp(1j*phi/L)
        H[i, j] = -t*ph; H[j, i] = -t*np.conj(ph)
        S[i, j] = ph
    J = -1j*t*(S - S.conj().T)
    return H, J

out = {"meta": {"model": "L=4 环 + AB 磁通 phi", "t": 1.0}, "rows": []}
for phi in (0.0, np.pi/2, np.pi):
    H, J = build(4, phi)
    w, V = np.linalg.eigh(H)
    g = V[:, 0]
    Jg = J @ g
    Jm = float(np.real(np.vdot(g, Jg)))
    A2 = float(np.real(np.vdot(Jg, Jg)))
    var = A2 - Jm**2
    intS = float(np.sum(np.abs(V.conj().T @ Jg)**2))
    out["rows"].append({"phi": round(float(phi), 4), "J_mean": round(Jm, 6),
                        "A2": round(A2, 6), "var": round(var, 6), "intS": round(intS, 6),
                        "check_var": round(var - (intS - Jm**2), 8),
                        "ratio_var_A2": round(var/A2, 6) if A2 else None})
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
