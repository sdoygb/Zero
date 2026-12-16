#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""对 HW 扫描结果做 sigma = A C^a kappa^b 的对数拟合.

输入：ZeroGPU/results/*.json（列表，含 C、kappa、sigma、blowup）
输出：ZeroGPU/results/hw_fit.json
"""
import json, glob, sys
import numpy as np

files = sys.argv[1:] or ["ZeroGPU/results/hw_scan.json", "ZeroGPU/results/hw_nu.json",
                         "ZeroGPU/results/hw_conv.json"]
rows = []
for f in files:
    try:
        for r in json.load(open(f)):
            if r.get("blowup") or r.get("sigma") is None:
                continue
            if r.get("sigma", 0) <= 0:
                continue
            rows.append(r)
    except FileNotFoundError:
        pass

# 去重（同 C、kappa 取最后一次）
best = {}
for r in rows:
    best[(r["C"], r["kappa"])] = r
rows = list(best.values())

print(f"可用点 {len(rows)}：")
for r in rows:
    print(f"  C={r['C']:.2f} kappa={r['kappa']:.2f} N={r.get('N','?')} nu={r.get('nu','?')}  sigma={r['sigma']:.4e}")

if len(rows) >= 4:
    X = np.array([[1.0, np.log(r["C"]), np.log(r["kappa"])] for r in rows])
    y = np.array([np.log(r["sigma"]) for r in rows])
    coef, res, *_ = np.linalg.lstsq(X, y, rcond=None)
    pred = X @ coef
    ss_res = float(np.sum((y-pred)**2)); ss_tot = float(np.sum((y-y.mean())**2))
    r2 = 1 - ss_res/ss_tot if ss_tot > 0 else float("nan")
    out = dict(n=len(rows), logA=float(coef[0]), A=float(np.exp(coef[0])),
               a_C=float(coef[1]), b_kappa=float(coef[2]), R2=r2, points=rows)
    print(f"拟合：sigma = {out['A']:.3e} * C^{out['a_C']:.2f} * kappa^{out['b_kappa']:.2f}  R2={r2:.3f}")
    with open("ZeroGPU/results/hw_fit.json", "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("saved hw_fit")
else:
    print("点数不足（<4），未拟合")
