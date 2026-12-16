#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd129_A.py — 缺口⑧：A 的选择（J vs n0）对 S_A 与 ∫S_A 的影响。
同一个基态（L=4 开边界链），换 A，看谱权第零矩是否变。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd129_A.json")
L = 4; t = 1.0
H = np.zeros((L, L), complex); S = np.zeros((L, L), complex)
for i in range(L-1):
    H[i,i+1] = H[i+1,i] = -t; S[i,i+1] = 1.0
J = -1j*t*(S - S.T)
n0 = np.zeros((L,L)); n0[0,0] = 1.0
w, V = np.linalg.eigh(H); g = V[:,0]
rows = []
for name, A in (("J", J), ("n0", n0)):
    Ag = A @ g
    A2 = float(np.real(np.vdot(Ag, Ag)))
    S = np.array([abs(np.vdot(V[:,n], Ag))**2 for n in range(L)])
    rows.append({"A": name, "intS": round(float(S.sum()),6), "A2": round(A2,6),
                 "ratio": round(float(S.sum()/A2),8) if A2 else None,
                 "n_peaks": int((S>1e-6).sum())})
out = {"meta": {"model": "L=4 开边界链，同一基态换 A"}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
