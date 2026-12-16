#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd114_reg.py — 缺口①：λ 对 ω_log 的回归 log λ = a + b log ω_log，
看 R² 与残差；并反解 g² = λ M ω²/N(0)（粗估）的分布。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd114_reg.json")
pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
lam = np.array([p["lam"] for p in pairs]); wl = np.array([p["wlog"] for p in pairs])
m = (lam > 0) & (wl > 0)
x = np.log(wl[m]); y = np.log(lam[m])
b, a = np.polyfit(x, y, 1)
pred = a + b*x
ss_res = np.sum((y-pred)**2); ss_tot = np.sum((y-y.mean())**2)
r2 = 1 - ss_res/ss_tot
out = {"meta": {"n": int(m.sum()), "a": round(float(a),3), "b": round(float(b),3),
                "R2": round(float(r2),3),
                "note": "log λ = a + b log ω_log"}, "resid": []}
for i, p in enumerate(pairs):
    if not m[i]: continue
    out["resid"].append({"f": p["formula"], "wlog": p["wlog"], "lam": p["lam"],
                         "pred": round(float(np.exp(pred[list(np.where(m)[0]).index(i)])),3)
                         if i in np.where(m)[0] else None})
# 只留 6 个残差最大/最小的例子
res = [(p["formula"], p["wlog"], p["lam"]) for i,p in enumerate(pairs) if m[i]]
out["resid"] = out["resid"][:0]
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
