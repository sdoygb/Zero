#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd119_scale.py — 缺口②：S_A 总和随 L 的标度（L=2,4,6,8 的简化 Fock ED）。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd119_scale.json")
t, D = 1.0, 0.5
rows = []
for L in (2, 4, 6, 8):
    # 简化 Fock：|0> + L 个双占 + L 个单占（1+2L 维）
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
                 "peak": round(float(S.max()),4), "n_peaks": int((S>1e-6).sum())})
json.dump({"rows": rows}, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps({"rows": rows}, ensure_ascii=False, indent=1))
print("saved", OUT)
