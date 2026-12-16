#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb180：辐照损伤的 dpa 换算（外部换算因子 F）.

dpa = wall_load [MW/m^2] * years * duty * 10 [dpa per MW yr/m^2]（钢）
输出：ZeroGPU/results/zb180_dpa.json
"""
import json

OUT = "ZeroGPU/results/zb180_dpa.json"
DPA_PER_MWYR = 10.0  # 钢：1 MW yr/m^2 ~ 10 dpa（外部换算）

cases = {
    "ITER": dict(wall=0.82, years=10.0, duty=0.3),
    "DEMO": dict(wall=1.91, years=20.0, duty=0.5),
    "DEMO_full": dict(wall=1.91, years=20.0, duty=1.0),
}

res = {}
for name, c in cases.items():
    dpa = c["wall"] * c["years"] * c["duty"] * DPA_PER_MWYR
    res[name] = dict(wall=c["wall"], years=c["years"], duty=c["duty"], dpa=dpa)

print("=" * 62)
print("Zb180：dpa 换算（钢，10 dpa per MW yr/m^2）")
for name, c in res.items():
    print(f"  {name:10s} 壁负载={c['wall']:.2f} MW/m²  {c['years']:.0f} yr  duty={c['duty']:.1f}  "
          f"dpa={c['dpa']:.1f}")
print("=" * 62)
print("判定：dpa 是外部换算；缺陷演化与材料寿命需要多尺度模型，库内无。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
