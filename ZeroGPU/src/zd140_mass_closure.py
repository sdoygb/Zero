#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd140_mass_closure.py — 理论闭合检验：γ_exp = γ_band(GGA DOS) × (1+λ)。
λ 取文献（McMillan/AD）；看比值是否回到 1，以及反解的 λ_eff=γ_exp/γ_band-1 与文献 λ 的关系。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd140_mass_closure.json")
d = json.load(open(os.path.join(ZERO, "ZeroGPU", "results", "zd139_mp_dos.json")))
LAM = {"Al":0.43,"Cu":0.13,"Fe":0.20,"Nb":1.00,"V":0.80,"Mo":0.42,"Ta":0.70,
       "W":0.28,"Ni":0.30,"Pd":0.30,"Pt":0.40}
rows = []
for r in d["rows"]:
    f = r["f"]
    if "gamma" not in r or f not in LAM: continue
    gb, ge, lam = r["gamma"], r["gamma_lit"], LAM[f]
    rows.append({"f": f, "gamma_band": gb, "gamma_exp": ge, "lambda_lit": lam,
                 "pred": round(float(gb*(1+lam)),2),
                 "ratio_pred_exp": round(float(gb*(1+lam)/ge),3),
                 "lambda_eff": round(float(ge/gb - 1),3)})
rat = np.array([r["ratio_pred_exp"] for r in rows])
lam_eff = np.array([r["lambda_eff"] for r in rows])
lam_lit = np.array([r["lambda_lit"] for r in rows])
out = {"meta": {"n": len(rows), "median_ratio": round(float(np.median(rat)),3),
                "mean_ratio": round(float(np.mean(rat)),3),
                "corr_lambda": round(float(np.corrcoef(lam_eff, lam_lit)[0,1]),3),
                "note": "γ_exp=γ_band(1+λ); λ_eff=γ_exp/γ_band-1"}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
