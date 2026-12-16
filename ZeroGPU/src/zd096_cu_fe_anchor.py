#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd096_cu_fe_anchor.py — 用 Al 标定的 g² 作为“通用电声耦合尺度”，
算 Cu/Fe 在 293 K 的 ρ，与实测 1.68e-8 / 9.71e-8（比 5.78）对照。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd096_cu_fe_anchor.json")
E = 1.602176634e-19; M = 9.1093837015e-31; MEV_K = 11.6045
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
# Al 标定的 g²
r = jarvis["JVASP-816"]
x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
def gamma_of(xs, ys, T):
    return float(np.trapezoid(ys/np.expm1(np.maximum(xs*MEV_K/T, 1e-9)), xs))
n_al = 1.81e29; rho0_al = 1.2e-10
g2_al = (2.65e-8-rho0_al)*n_al*E*E/(M*gamma_of(x, y, 300))
# Cu/Fe 没有 α²F：用 Al 的谱形 + 各自的 n，看量级
MAT = {"Cu": {"n": 8.5e28, "rho_meas": 1.68e-8},
       "Fe": {"n": 1.7e29, "rho_meas": 9.71e-8}}
out = {"meta": {"g2_Al": float(f"{g2_al:.3e}"), "note": "Cu/Fe 用 Al 的 α²F 谱形 + 各自 n"},
       "rows": []}
for name, m in MAT.items():
    model = g2_al*gamma_of(x, y, 293.15)*M/(m["n"]*E*E)
    out["rows"].append({"f": name, "n": m["n"], "rho_model": float(f"{model:.3e}"),
                        "rho_meas": m["rho_meas"],
                        "ratio_model_meas": round(float(model/m["rho_meas"]),3)})
cu = out["rows"][0]["rho_model"]; fe = out["rows"][1]["rho_model"]
out["meta"]["model_ratio_Fe_Cu"] = round(float(fe/cu),3)
out["meta"]["meas_ratio_Fe_Cu"] = 5.78
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
