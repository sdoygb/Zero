#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd106_al_varJ.py — Al 的 <J^2> 估计与 Γ(T) 的对照：
<J^2> ≈ (n e v_F)^2，Γ 取 zd084 的 g²Γ 结果，看 Γ/<J^2> 的比例。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd106_al_varJ.json")
E = 1.602176634e-19; M = 9.1093837015e-31; MEV_K = 11.6045
n = 1.81e29; vF = 2.03e6  # Al 的费米速度 m/s
A2 = (n*E*vF)**2
# Γ(T) 从 zd084 的 g² 与 α²F
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
r = jarvis["JVASP-816"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
def gamma(T):
    return float(np.trapezoid(y/np.expm1(np.maximum(x*MEV_K/T, 1e-9)), x))
g2 = (2.65e-8-1.2e-10)*n*E*E/(M*gamma(300))
rows = []
for T in (77, 100, 200, 300):
    g = g2*gamma(T)*M/(n*E*E)   # 由 ρ=g²Γm/(ne²) 反推的 Γ 值（与 ρ 同单位）
    rows.append({"T": T, "rho_model": float(f"{g:.3e}"),
                 "ratio_rho_A2": float(f"{g/A2:.3e}")})
out = {"meta": {"n": n, "vF": vF, "A2": float(f"{A2:.3e}"),
                "note": "A2=(n e vF)^2；ratio=ρ/A2（量纲不同，只看趋势）"}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
