#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd058_two_branch.py — 把「非中心态」读成材料的两支不等权（两元素/两子格），
在 3DSC 上检验：两支越不等权，Tc 是否越低（配对让两支等权）。"""
import csv, glob, json, os, re, statistics
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd058_two_branch.json")
rows = []
for f in glob.glob(os.path.join(os.path.dirname(ZERO), "Zero261117", "data", "external", "3dsc_*.csv")):
    rows += list(csv.DictReader(open(f)))

def comp(f):
    d = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", f or ""):
        d[el] = d.get(el, 0.0) + (float(n) if n else 1.0)
    return d

recs = []
for r in rows:
    try: tc = float(r.get("tc"))
    except (TypeError, ValueError): continue
    if tc <= 0: continue
    d = comp(r.get("formula_sc"))
    if len(d) != 2: continue
    vals = sorted(d.values())
    imb = abs(vals[0] - vals[1]) / (vals[0] + vals[1])
    recs.append({"tc": tc, "imb": imb, "formula": r.get("formula_sc")})

X = np.array([r["imb"] for r in recs]); Y = np.log(np.array([r["tc"] for r in recs]))
corr = round(float(np.corrcoef(X, Y)[0, 1]), 3) if len(recs) > 10 else None

def st(sub):
    v = [r["tc"] for r in sub]
    return {"n": len(v), "median": round(statistics.median(v), 3) if v else None,
            "mean": round(statistics.mean(v), 3) if v else None}
bins = {"imb<0.1": [r for r in recs if r["imb"] < 0.1],
        "0.1-0.3": [r for r in recs if 0.1 <= r["imb"] < 0.3],
        ">=0.3": [r for r in recs if r["imb"] >= 0.3]}
out = {"meta": {"n_binary": len(recs), "note": "两支不等权=两元素化学计量差/(和)；Tc K"},
       "corr_imb_vs_log_tc": corr,
       "bins": {k: st(v) for k, v in bins.items()},
       "top_equal": sorted([{"f": r["formula"], "tc": r["tc"], "imb": round(r["imb"], 3)}
                            for r in recs if r["imb"] < 0.1], key=lambda z: -z["tc"])[:10]}
json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
