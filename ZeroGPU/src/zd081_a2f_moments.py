#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd081_a2f_moments.py — 修 ω_log 单位（meV→K，×11.6045），复核 α²F 的两个矩。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd081_a2f_moments.json")
pairs = {p["jid"]: p for p in json.load(open(os.path.join(
    ZERO, "_staging/实验Tc_匹配.json")))["pairs"]}
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
MEV_K = 11.6045

recs = []
for jid, p in pairs.items():
    j = jarvis.get(jid)
    if not j or "a2F_original_x" not in j: continue
    x = np.array(j["a2F_original_x"], float)
    y = np.array(j["a2F_original_y"], float)
    m = x > 0; x, y = x[m], y[m]
    lam = 2*np.trapezoid(y/x, x)
    if lam <= 0: continue
    wlog = np.exp(2/lam*np.trapezoid(y*np.log(x*MEV_K)/x, x))
    ldb = p.get("lam"); wdb = p.get("wlog")
    if ldb is None or wdb is None: continue
    recs.append({"jid": jid, "lam_ratio": round(float(lam)/ldb,3),
                 "wlog_ratio": round(float(wlog)/wdb,3)})
lr = np.array([r["lam_ratio"] for r in recs]); wr = np.array([r["wlog_ratio"] for r in recs])
lr = lr[np.isfinite(lr)]; wr = wr[np.isfinite(wr)]
out = {"meta": {"n": len(recs),
                "lam_median": round(float(np.median(lr)),3),
                "lam_iqr": [round(float(x),3) for x in np.percentile(lr,[25,75])],
                "wlog_median": round(float(np.median(wr)),3),
                "wlog_iqr": [round(float(x),3) for x in np.percentile(wr,[25,75])],
                "wlog_range": [round(float(wr.min()),3), round(float(wr.max()),3)],
                "note": "α²F x 视为 meV，ω_log 乘 11.6045 后与库里的 K 值比"},
       "sample": recs[:8]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
