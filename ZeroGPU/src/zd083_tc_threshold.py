#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd083_tc_threshold.py — Tc 判据改为门槛竞争：解 Γ(T)=2Δ(T)=3.52T，
与 eliashberg_full 的 Tc 对照。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd083_tc_threshold.json")
pairs = {p["jid"]: p for p in json.load(open(os.path.join(
    ZERO, "_staging/实验Tc_匹配.json")))["pairs"]}
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
me = {r["jid"]: r for r in json.load(open(os.path.join(
    os.path.dirname(ZERO), "Zero261117", "data", "eliashberg_full.json")))["rows"]}
MEV_K = 11.6045

def gamma(T, x, y):
    w = x*MEV_K
    nb = 1.0/np.expm1(np.maximum(w/T, 1e-9))
    return np.trapezoid(y*nb, x)

def tc_solve(x, y):
    f = lambda T: gamma(T, x, y) - 3.52*T
    lo, hi = 0.2, 500.0
    if f(lo) < 0: return None
    for _ in range(80):
        mid = 0.5*(lo+hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)

recs = []
for jid, p in pairs.items():
    j = jarvis.get(jid); m = me.get(jid, {})
    if not j or "a2F_original_x" not in j or not m: continue
    x = np.array(j["a2F_original_x"], float); y = np.array(j["a2F_original_y"], float)
    mm = x > 0; x, y = x[mm], y[mm]
    Tc_ref = m.get("Tc_full")
    if not Tc_ref or Tc_ref <= 0: continue
    Tc = tc_solve(x, y)
    if Tc is None: continue
    recs.append({"jid": jid, "Tc_solved": round(Tc,2), "Tc_elias": round(Tc_ref,2),
                 "ratio": round(Tc/Tc_ref,3)})
r = np.array([x["ratio"] for x in recs]); r = r[np.isfinite(r)]
out = {"meta": {"n": len(recs),
                "ratio_median": round(float(np.median(r)),3),
                "ratio_iqr": [round(float(x),3) for x in np.percentile(r,[25,75])],
                "ratio_range": [round(float(r.min()),3), round(float(r.max()),3)],
                "note": "解 Γ(T)=3.52T（BCS 2Δ=3.52Tc）得 Tc，与 eliashberg Tc 比"},
       "sample": recs[:10]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
