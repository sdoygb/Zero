#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd057_noncentral_tc.py — 把「非中心态」映射到材料的磁化（自旋两分支不平衡），
检验它在 3DSC 上对 Tc 的压制（pair breaking 的 Zero 读法）。"""
import csv, glob, json, os, statistics
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd057_noncentral_tc.json")
rows = []
for f in glob.glob(os.path.join(os.path.dirname(ZERO), "Zero261117", "data", "external", "3dsc_*.csv")):
    rows += list(csv.DictReader(open(f)))

def f(x):
    try: return float(x)
    except (TypeError, ValueError): return None

recs = []
for r in rows:
    tc = f(r.get("tc"))
    if tc is None or tc <= 0: continue
    mag = f(r.get("total_magnetization_2"))
    nm = str(r.get("is_magnetic_2")).lower() == "true"
    recs.append({"tc": tc, "mag": mag, "nm": nm, "type": r.get("magnetic_type_2"),
                 "formula": r.get("formula_sc")})

def stats(sub):
    v = [x["tc"] for x in sub]
    return {"n": len(v), "median": round(statistics.median(v), 3) if v else None,
            "mean": round(statistics.mean(v), 3) if v else None,
            "max": round(max(v), 2) if v else None}

nm = [x for x in recs if not x["nm"]]
mg = [x for x in recs if x["nm"]]
# magnetization magnitude vs tc (only where mag parsed)
mm = [(abs(x["mag"]), x["tc"]) for x in recs if x["mag"] is not None]
mm = [(a, t) for a, t in mm if a > 0]
corr = None
if len(mm) > 10:
    a = np.array([x[0] for x in mm]); t = np.array([x[1] for x in mm])
    corr = round(float(np.corrcoef(np.log1p(a), np.log(t))[0, 1]), 3)

out = {
  "meta": {"n_rows": len(recs), "note": "3DSC 全部行；非中心态→总磁化|m|；Tc 单位 K"},
  "nonmagnetic": stats(nm), "magnetic": stats(mg),
  "by_type": {k: stats([x for x in recs if x["type"] == k]) for k in sorted({x["type"] for x in recs if x["type"]})},
  "corr_log_mag_vs_log_tc": corr,
  "top_magnetic": sorted([{"f": x["formula"], "tc": x["tc"], "mag": x["mag"]} for x in mg],
                         key=lambda z: -z["tc"])[:10],
}
json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
