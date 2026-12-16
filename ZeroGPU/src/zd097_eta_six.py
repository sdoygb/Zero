#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd097_eta_six.py — 非中心态六因素的合成：每个材料的六项与 η。
公式见 _staging/非中心态六因素推导_20261204.md §1–§7。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd097_eta_six.json")

# 固定项（与材料无关的参考量）
THETA = 0.039577166          # θ_κ
ETA_THETA = THETA/(np.pi/12) # 0.1512
ETA_B = 0.0                  # 封闭系统（S=V）边界项恒为常数
ETA_REC = 1.0 - 0.7346       # Zc074 的 H2O 顶记录权重 0.7346
ETA_L2 = 0.0                 # 严格 2:1:1

def eta_spin_h2(T=300.0):
    J, K, S = -0.0017, -0.1603, 0.7529
    Em = -1 + (J+K)/(1+S**2); Ep = -1 + (J-K)/(1-S**2)
    dE = (Ep-Em)*27.211386245988
    return float(np.tanh(dE/(2*8.617333262e-5*T)))

MAT = {
 "H2":  {"fill": 1.00, "spin": eta_spin_h2(300), "rec": ETA_REC, "L2": ETA_L2},
 "Cu":  {"fill": 1.00, "spin": 0.0,               "rec": ETA_REC, "L2": ETA_L2},
 "Fe":  {"fill": 0.20, "spin": float(np.tanh(0.1/(2*8.617333262e-5*300))),
         "rec": ETA_REC, "L2": ETA_L2},
 "Cr3Ir":{"fill": 0.05, "spin": 0.0,              "rec": ETA_REC, "L2": ETA_L2},
 "Al":  {"fill": 1.00, "spin": 0.0,               "rec": ETA_REC, "L2": ETA_L2},
}
out = {"meta": {"eta_theta": round(float(ETA_THETA),4), "eta_b": ETA_B,
                "eta_rec": round(float(ETA_REC),4), "eta_L2": ETA_L2},
       "rows": []}
for name, m in MAT.items():
    eta = float(np.sqrt(m["spin"]**2 + m["fill"]**2 + ETA_THETA**2 +
                        ETA_B**2 + m["rec"]**2 + m["L2"]**2))
    out["rows"].append({"f": name, "spin": round(m["spin"],4), "fill": round(m["fill"],4),
                        "theta": round(float(ETA_THETA),4), "b": ETA_B,
                        "rec": round(m["rec"],4), "L2": m["L2"], "eta": round(eta,4)})
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
