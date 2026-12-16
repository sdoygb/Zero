#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd080_a2f_verify.py — 用 JARVIS 的 α²F 反算 λ、ω_log，与库里的 λ、ω_log 对照，
检验 Zero 的 Γ=∫S_A n_bath 公式在真实谱上的自洽性。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd080_a2f_verify.json")
pairs = {p["jid"]: p for p in json.load(open(os.path.join(
    ZERO, "_staging/实验Tc_匹配.json")))["pairs"]}
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}

recs = []
for jid, p in pairs.items():
    j = jarvis.get(jid)
    if not j or "a2F_original_x" not in j: continue
    x = np.array(j["a2F_original_x"], float)
    y = np.array(j["a2F_original_y"], float)
    mask = x > 0
    x, y = x[mask], y[mask]
    lam = 2*np.trapezoid(y/x, x)
    wlog = np.exp(2/lam*np.trapezoid(y*np.log(x)/x, x))
    lam_db = p.get("lam"); wlog_db = p.get("wlog")
    if lam_db is None: continue
    recs.append({"jid": jid, "rho_lam": round(float(lam),4), "db_lam": lam_db,
                 "ratio_lam": round(float(lam)/lam_db,3),
                 "rho_wlog": round(float(wlog),2), "db_wlog": wlog_db,
                 "ratio_wlog": round(float(wlog)/wlog_db,3)})
ratios = np.array([r["ratio_lam"] for r in recs])
ratios = ratios[np.isfinite(ratios)]
out = {"meta": {"n": len(recs),
                "lambda_ratio_median": round(float(np.median(ratios)),3),
                "lambda_ratio_iqr": [round(float(x),3) for x in np.percentile(ratios,[25,75])],
                "lambda_ratio_range": [round(float(ratios.min()),3), round(float(ratios.max()),3)],
                "note": "从 α²F 直接积分得 λ、ω_log，与库里的 λ、ω_log 比"},
       "sample": recs[:8]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
