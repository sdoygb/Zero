#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd134_L10.py — 缺口②：L=10 简化 Fock 的 S_A 总和，与 zd119 的 L=2..8 连成趋势。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd134_L10.json")
t, D = 1.0, 0.5
rows = []
for L in (2, 4, 6, 8, 10, 12):
    n = 1 + 2*L
    H = np.zeros((n,n))
    for i in range(1, L+1):
        H[i,i] = -2*t; H[0,i] = H[i,0] = -D
    for i in range(L+1, 2*L+1):
        H[i,i] = -t
    w, V = np.linalg.eigh(H)
    g = V[:,0]
    A = np.zeros((n,n))
    for i in range(1, L+1): A[i,0] = 1.0
    Ag = A @ g
    S = np.array([abs(np.vdot(V[:,k], Ag))**2 for k in range(n)])
    rows.append({"L": L, "dim": n, "sum": round(float(S.sum()),4),
                 "sum_over_L": round(float(S.sum()/L),4)})
out = {"rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
