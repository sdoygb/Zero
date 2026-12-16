#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd098_synthesis.py — 六因素的三种合成（RMS/平均/最大），
检验五材料的排序是否稳定。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd098_synthesis.json")
src = json.load(open(os.path.join(ZERO, "ZeroGPU", "results", "zd097_eta_six.json")))
labels = ["spin", "fill", "theta", "b", "rec", "L2"]

out = {"meta": {"note": "RMS=sqrt(sum/6)；平均=sum/6；最大=max"}, "rows": []}
for r in src["rows"]:
    v = np.array([r[k] for k in labels], float)
    rms = float(np.sqrt(np.mean(v**2))); mean = float(np.mean(v)); mx = float(np.max(v))
    out["rows"].append({"f": r["f"], "rms": round(rms,4), "mean": round(mean,4), "max": round(mx,4)})
# 排序稳定性
order_rms = [x["f"] for x in sorted(out["rows"], key=lambda z: z["rms"])]
order_mean = [x["f"] for x in sorted(out["rows"], key=lambda z: z["mean"])]
order_max = [x["f"] for x in sorted(out["rows"], key=lambda z: z["max"])]
out["meta"]["order_rms"] = order_rms; out["meta"]["order_mean"] = order_mean
out["meta"]["order_max"] = order_max
out["meta"]["stable"] = (order_rms == order_mean == order_max)
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
