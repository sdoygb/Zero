#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd082_gamma_T.py — 用 α²F 与 n_B(ω,T) 算 Γ(T)=∫α²F(ω)n_B(ω,T)dω，
并取 2Δ 门槛：Γ(Tc) 与 eliashberg_full 的 Tc 对照。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd082_gamma_T.json")
pairs = {p["jid"]: p for p in json.load(open(os.path.join(
    ZERO, "_staging/实验Tc_匹配.json")))["pairs"]}
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
me = {r["jid"]: r for r in json.load(open(os.path.join(
    os.path.dirname(ZERO), "Zero261117", "data", "eliashberg_full.json")))["rows"]}
MEV_K = 11.6045

def gamma(T, x, y):
    w = x*MEV_K  # K
    nb = 1.0/np.expm1(np.maximum(w/T, 1e-9))
    return np.trapezoid(y*nb, x)

recs = []
for jid, p in pairs.items():
    j = jarvis.get(jid); m = me.get(jid, {})
    if not j or "a2F_original_x" not in j or not m: continue
    x = np.array(j["a2F_original_x"], float)
    y = np.array(j["a2F_original_y"], float)
    mm = x > 0; x, y = x[mm], y[mm]
    Tc = m.get("Tc_full")
    if not Tc or Tc <= 0: continue
    g_Tc = gamma(Tc, x, y)
    g_300 = gamma(300.0, x, y)
    g_4 = gamma(4.0, x, y)
    recs.append({"jid": jid, "Tc": round(Tc,2), "gamma_Tc": round(float(g_Tc),4),
                 "gamma_300": round(float(g_300),4), "gamma_4": round(float(g_4),4),
                 "ratio_300_Tc": round(float(g_300/g_Tc),2) if g_Tc else None})
gt = np.array([r["gamma_Tc"] for r in recs])
out = {"meta": {"n": len(recs),
                "gamma_Tc_median": round(float(np.median(gt)),4),
                "gamma_Tc_iqr": [round(float(x),4) for x in np.percentile(gt,[25,75])],
                "gamma_300_over_Tc_median": round(float(np.median(
                    [r["ratio_300_Tc"] for r in recs if r["ratio_300_Tc"]])),2),
                "note": "Γ(T)=∫α²F n_B dω；Tc 取 eliashberg_full；对照量是 Γ(300)/Γ(Tc)"},
       "sample": recs[:8]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
