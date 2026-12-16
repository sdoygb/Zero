#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd100_eta_six_v2.py — 六因素合成（v2）：填充改用 s/p 的 4 电子半满参考，
让 Cu/Al 区分；其余五项同 v1。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd100_eta_six_v2.json")
THETA = 0.039577166
ETA_THETA = THETA/(np.pi/12)
ETA_B = 0.0
ETA_REC = 1.0 - 0.7346
ETA_L2 = 0.0

def eta_spin_h2(T=300.0):
    J, K, S = -0.0017, -0.1603, 0.7529
    Em = -1 + (J+K)/(1+S**2); Ep = -1 + (J-K)/(1-S**2)
    dE = (Ep-Em)*27.211386245988
    return float(np.tanh(dE/(2*8.617333262e-5*T)))

# fill 用 s/p 价电子（半满=4）
MAT = {
 "H2":   {"sp":1, "spin": eta_spin_h2(300)},
 "Cu":   {"sp":1, "spin": 0.0},
 "Al":   {"sp":3, "spin": 0.0},
 "Fe":   {"sp":2, "spin": float(np.tanh(0.1/(2*8.617333262e-5*300)))},
 "Cr3Ir":{"sp":2, "spin": 0.0},
}
out = {"meta": {"eta_theta": round(float(ETA_THETA),4), "eta_b": ETA_B,
                "eta_rec": round(float(ETA_REC),4), "eta_L2": ETA_L2,
                "fill_ref": "s/p 半满=4"},
       "rows": []}
for name, m in MAT.items():
    fill = abs(m["sp"]-4)/4.0
    eta = float(np.sqrt(m["spin"]**2 + fill**2 + ETA_THETA**2 + ETA_B**2 + ETA_REC**2 + ETA_L2**2))
    out["rows"].append({"f": name, "sp": m["sp"], "fill": round(fill,3),
                        "spin": round(m["spin"],4), "eta": round(eta,4)})
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
