#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd077_h2_eta.py — H2 的两支自旋权重 η(T)：用 Zb110 的 J,K,S 算 E±，
η=tanh(ΔE/2T)，求两支 2:1（η=1/3）的温度，与 2/9 的关系。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd077_h2_eta.json")
J, K, S = -0.0017, -0.1603, 0.7529      # Ha, Zb110 命题 1.3（R=1.4）
EV = 27.211386245988; KB = 8.617333262e-5

Em = -1.0 + (J + K)/(1 + S**2)   # 单态（空间对称）
Ep = -1.0 + (J - K)/(1 - S**2)   # 三重态（空间反对称）
dE = Ep - Em
dE_eV = dE*EV
T21 = dE/(2*np.arctanh(1/3))     # 两支 2:1（η=1/3）的温度，Ha
T21_K = T21*EV/KB
# η(T)=tanh(ΔE/2T)
def eta(T_K):
    return np.tanh(dE_eV/(2*KB*T_K))
# 2/9 恒等式的温度：p q=2/9 ⇔ η=1/3（同一温度）
out = {"meta": {"J_Ha": J, "K_Ha": K, "S": S,
                "E_singlet_Ha": round(Em,4), "E_triplet_Ha": round(Ep,4),
                "dE_Ha": round(dE,4), "dE_eV": round(dE_eV,3),
                "T_eta_1_3_K": round(T21_K,1),
                "note": "η(T)=tanh(ΔE/2T)；2:1 ⇔ η=1/3 ⇔ pq=2/9"},
       "table": [{"T_K": t, "eta": round(float(eta(t)),5)} for t in
                 [10,50,100,300,1000,1e4,T21_K,1e5,2e5,3e5,1e6]]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
