#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd104_var_J_mb.py — 两电子（Slater 行列式，两个最低轨道）：
<J> 可能非零，检验 Var_0(J)=<J^2>-<J>^2 与 int S_J=<J^2>。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd104_var_J_mb.json")

def build(L, t=1.0):
    S = np.zeros((L, L), complex)
    for i in range(L):
        S[i, (i+1) % L] = 1.0
    H = -t*(S + S.T)
    J = -1j*t*(S - S.T)
    return H, J

out = {"meta": {"model": "L=4 环，两电子占据两个最低轨道（Slater）"}, "rows": []}
for L in (4, 6):
    H, J = build(L)
    w, V = np.linalg.eigh(H)
    # 两电子占据最低两个轨道（自旋简并，取同一自旋）
    k1, k2 = V[:, 0], V[:, 1]
    # J_tot = j1 + j2 在 Slater 行列式上的矩阵元：<J> = <k1|J|k1> + <k2|J|k2>
    j1 = np.vdot(k1, J @ k1).real
    j2 = np.vdot(k2, J @ k2).real
    Jmean = j1 + j2
    # <J^2>: 单体算符在两次量子化下，<J^2> = <J>^2 + sum_{i,j} |<i|J|j>|^2 n_i(1-n_j)
    occ = [0, 1]
    var = 0.0
    for i in range(L):
        for j in range(L):
            ni = 1.0 if i in occ else 0.0
            nj = 1.0 if j in occ else 0.0
            var += abs(np.vdot(V[:, i], J @ V[:, j]))**2 * ni * (1.0 - nj)
    A2 = Jmean**2 + var
    out["rows"].append({"L": L, "J_mean": round(Jmean, 6), "var_J": round(var, 8),
                        "A2": round(A2, 8), "ratio_var_A2": round(var/A2, 8) if A2 else None})
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
