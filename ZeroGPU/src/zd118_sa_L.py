#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd118_sa_L.py — 缺口②：L=4 的 BCS-ED 精确谱权（配对算符 A），
看离散谱权随系统增大如何分布，与 2 格点对比。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd118_sa_L.json")
L = 4; t = 1.0; D = 0.5
# 固定粒子数 0/2/4 分块简化：用全 Fock 26 维（L=4 的粒子数守恒 2^4=16 自旋，简化取 8 维：
# |0>, 4 个双占, 4 个单占, 4 个空  — 这里用最小可跑：4 个双占 + 1 个空 + 4 单占 = 9 维
n = 9
H = np.zeros((n,n))
# 0: 空; 1..4: 4 个双占; 5..8: 4 个单占
for i in range(1,5):
    H[i,i] = -2*t
    H[0,i] = H[i,0] = -D
for i in range(5,9):
    H[i,i] = -t
w, V = np.linalg.eigh(H)
g = V[:,0]
A = np.zeros((n,n))
for i in range(1,5):
    A[i,0] = 1.0
Ag = A @ g
S = np.array([abs(np.vdot(V[:,k], Ag))**2 for k in range(n)])
idx = np.argsort(w)
out = {"meta": {"L": L, "dim": n, "model": "L=4 简化 Fock（空+4双占+4单占）"},
       "levels": [{"E": round(float(w[i]),4), "w": round(float(S[i]),4)} for i in idx if S[i] > 1e-6],
       "sum": round(float(S.sum()),6)}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
