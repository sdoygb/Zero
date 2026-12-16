#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb181：HTS 的上临界场温度标度（Ginzburg–Landau，F）.

B_c2(T) = B_c2(0) [1 - (T/T_c)^2]
给定 B_c2(0)、T_c，算 20 T 下的可用温度；或给定 T，算 B_c2。
参数取 REBCO 的代表值（T_c=90 K、B_c2(0)=100 T），是外部量级，不是库内导出。
输出：ZeroGPU/results/zb181_hts_bc2.json
"""
import json

OUT = "ZeroGPU/results/zb181_hts_bc2.json"
Tc = 90.0
Bc2_0 = 100.0

def bc2(T):
    return Bc2_0 * (1.0 - (T / Tc) ** 2)

rows = []
for T in (4.2, 20.0, 40.0, 60.0, 77.0, 85.0):
    rows.append(dict(T_K=T, Bc2_T=bc2(T)))

# 20 T 对应的温度
T20 = Tc * (1.0 - 20.0 / Bc2_0) ** 0.5

res = {"Tc_K": Tc, "Bc2_0_T": Bc2_0, "rows": rows, "T_at_20T_K": T20,
       "status": "GL form = F; Tc and Bc2(0) are external magnitudes, not derived here"}

print("=" * 60)
print("Zb181：HTS 上临界场（GL 形式，REBCO 代表值）")
print(f"  T_c={Tc} K  B_c2(0)={Bc2_0} T")
for r in rows:
    print(f"  T={r['T_K']:5.1f} K  B_c2={r['Bc2_T']:6.1f} T")
print(f"  20 T 对应温度 T={T20:.1f} K")
print("=" * 60)
print("档位：GL 形式 F；T_c 与 B_c2(0) 是外部量级；非声子配对是 C（Zd007）。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
