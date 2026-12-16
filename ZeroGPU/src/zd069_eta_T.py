#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd069_eta_T.py — 两块不等权 η(T) 的 mean-field：η=tanh(Δ/2T)，
τ=T/Tc；检验 η=1/3 时 pq=2/9、p²+q²=5/9，以及 η 在 Tc 的值。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd069_eta_T.json")
D0 = 1.764  # BCS Delta(0)/Tc

def Delta(tau):
    if tau >= 1: return 0.0
    return D0*np.tanh(1.74*np.sqrt(1.0/tau - 1.0))

def eta(tau):
    d = Delta(tau)
    if d == 0: return 0.0
    return np.tanh(d/(2.0*tau))

taus = [0.1,0.2,0.3,0.5,0.7,0.8,0.9,0.95,0.99,1.0]
tab = [{"tau": t, "Delta_over_Tc": round(Delta(t),4), "eta": round(eta(t),4),
        "pq": round((1-eta(t)**2)/4,4), "p2q2": round((1+eta(t)**2)/2,4)} for t in taus]
# eta=1/3 的 tau（数值求根）
lo, hi = 0.5, 1.0
for _ in range(80):
    mid = (lo+hi)/2
    if eta(mid) > 1/3: lo = mid
    else: hi = mid
tau_13 = (lo+hi)/2
# 2/9, 5/9 与 eta=1/3 的恒等式检查
e = 1/3
ident = {"pq_at_eta_1_3": (1-e**2)/4, "2/9": 2/9,
         "p2q2_at_eta_1_3": (1+e**2)/2, "5/9": 5/9}
out = {"meta": {"D0_over_Tc": D0, "note": "η=tanh(Δ/2T)；τ=T/Tc；pq=(1−η²)/4；p²+q²=(1+η²)/2"},
       "table": tab,
       "tau_at_eta_1_3": round(tau_13,4),
       "eta_at_Tc": round(eta(1.0),6),
       "identities": {k: round(float(v),6) for k,v in ident.items()},
       "identity_holds": {"pq": abs((1-e**2)/4 - 2/9) < 1e-12,
                           "p2q2": abs((1+e**2)/2 - 5/9) < 1e-12}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
