#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd084_al_rho.py — 用 Al 的 α²F 算 Γ(T)，以 293 K 实测 ρ 定 g²，
再看 ρ(T) 是否逐 T 对上（Al 是有 α²F 且有实测 ρ 的材料）。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd084_al_rho.json")
E = 1.602176634e-19; M = 9.1093837015e-31
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
al = jarvis["JVASP-816"]
x = np.array(al["a2F_original_x"], float); y = np.array(al["a2F_original_y"], float)
MEV_K = 11.6045
def gamma(T):
    w = x*MEV_K
    nb = 1.0/np.expm1(np.maximum(w/T, 1e-9))
    return float(np.trapezoid(y*nb, x))
# Al 的实测 ρ(T)（文献，Ω·m）
meas = {300: 2.65e-8, 200: 1.0e-8, 100: 2.3e-9, 77: 1.2e-9, 40: 5.0e-10, 20: 2.4e-10, 10: 1.2e-10}
n_al = 1.81e29
# 用 300 K 的实测定 g²
g2 = meas[300]*n_al*E*E/(M*gamma(300))
out = {"meta": {"jid": "JVASP-816", "n_Al": n_al, "g2_fit_at_300": float(f"{g2:.3e}"),
                "note": "ρ(T)=g²·Γ(T)·m/(ne²)；g² 由 300 K 实测定"},
       "table": [{"T": t, "rho_model": float(f"{g2*gamma(t)*M/(n_al*E*E):.3e}"),
                  "rho_meas": float(f"{meas[t]:.3e}"),
                  "ratio": round(float((g2*gamma(t)*M/(n_al*E*E))/meas[t]),3)}
                 for t in sorted(meas)]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
