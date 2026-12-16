#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd117_sa_exact.py — 缺口②：精确 S_A 的第一层。
2 格点 BCS（= 4 维 Fock：|0>, |↑↓>, |↑>, |↓>）的 ED 谱权，
与平均场 BCS 的 S_A(ω) 对比，看 2Δ 阈值在精确谱里还在不在。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd117_sa_exact.json")
# 两格点 Hubbard 型 BCS：H = -t Σ c†c + Δ Σ(c†c† + h.c.)（简化）
t, D = 1.0, 0.5
# 4 维：|0>, |↑↓>, |↑>, |↓>（按粒子数分块：0, 2, 1, 1）
H = np.zeros((4,4))
# |0> - |↑↓> 耦合（配对项）
H[0,1] = H[1,0] = -D
H[1,1] = -2*t  # 双占能量
# 单粒子块：|↑>, |↓> 各 -t（无配对）
H[2,2] = -t; H[3,3] = -t
w, V = np.linalg.eigh(H)
g = V[:,0]
# A = 配对算符 c†c†（把 |0> → |↑↓>）
A = np.zeros((4,4)); A[1,0] = 1.0
Ag = A @ g
S = np.array([abs(np.vdot(V[:,n], Ag))**2 for n in range(4)])
idx = np.argsort(w)
out = {"meta": {"model": "2格点 BCS，4维 Fock；A=配对算符"},
       "levels": [{"n": int(i), "E": round(float(w[i]),4), "weight": round(float(S[i]),4)} for i in idx],
       "sum_weights": round(float(S.sum()),6)}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
