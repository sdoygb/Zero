#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb179：中子壁负载与氚年耗（定义式）.

P_n = 0.8 P_fus（14.1/17.59）
A_wall = 4 pi^2 R a（圆环近似）
Gamma_T = P_fus / E_DT * 3u * 1 yr（满功率）
输出：ZeroGPU/results/zb179_neutron_wall.json
"""
import json
import math

OUT = "ZeroGPU/results/zb179_neutron_wall.json"
MeV_J = 1.602176634e-13
u = 1.66053906660e-27
yr = 3.15576e7
E_DT = 17.59

machines = {
    "ITER": dict(Pfus=500e6, R=6.2, a=2.0, duty=0.3),
    "SPARC": dict(Pfus=145e6, R=1.85, a=0.57, duty=0.1),
    "DEMO": dict(Pfus=2462e6, R=9.0, a=2.9, duty=0.5),
}

res = {}
for name, m in machines.items():
    Pn = 0.8 * m["Pfus"]
    A = 4.0 * math.pi ** 2 * m["R"] * m["a"]
    wall = Pn / A / 1e6
    Ndot = m["Pfus"] / (E_DT * MeV_J)
    mT_year = Ndot * yr * 3.0 * u
    res[name] = dict(wall_load_MWm2=wall, wall_area_m2=A,
                     tritium_full_power_kg_yr=mT_year,
                     tritium_duty_kg_yr=mT_year * m["duty"])

print("=" * 66)
print("Zb179：中子壁负载与氚年耗（定义式）")
for name, m in res.items():
    print(f"  {name:6s} 壁负载={m['wall_load_MWm2']:.2f} MW/m²  面积={m['wall_area_m2']:.0f} m²  "
          f"氚耗(满功率)={m['tritium_full_power_kg_yr']:.1f} kg/yr  "
          f"氚耗(duty)={m['tritium_duty_kg_yr']:.1f} kg/yr")
print("=" * 66)
print("判据（F）：TBR 1.05–1.15；全球民用氚库存约 20 kg。")
print("库内无中子输运与核数据：本表只给定义式。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
