#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd085_al_pb_nb.py — Al/Pb/Nb 三材料：α²F→Γ(T)→ρ(T)，加剩余电阻 ρ0，
300 K 一 点锚定 g²，其余温度做预言，与实测 ρ(T) 逐 T 比。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd085_al_pb_nb.json")
E = 1.602176634e-19; M = 9.1093837015e-31; MEV_K = 11.6045
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}

# n（m^-3）、ρ0（Ω·m）、实测 ρ(T)：文献量级
MAT = {
 "Al": {"jid": "JVASP-816", "n": 1.81e29, "rho0": 1.0e-10,
        "meas": {77: 1.2e-9, 100: 2.3e-9, 200: 1.0e-8, 300: 2.65e-8}},
 "Pb": {"jid": "JVASP-961", "n": 1.32e29, "rho0": 5.0e-10,
        "meas": {77: 4.0e-9, 100: 7.0e-9, 200: 3.0e-8, 300: 2.0e-7}},
 "Nb": {"jid": "JVASP-934", "n": 5.55e28, "rho0": 5.0e-10,
        "meas": {77: 3.0e-9, 100: 6.0e-9, 200: 2.5e-8, 300: 1.5e-7}},
}

out = {}
for name, m in MAT.items():
    r = jarvis.get(m["jid"])
    x = np.array(r["a2F_original_x"], float); y = np.array(r["a2F_original_y"], float)
    def gamma(T):
        w = x*MEV_K
        return float(np.trapezoid(y/np.expm1(np.maximum(w/T, 1e-9)), x))
    g2 = (m["meas"][300]-m["rho0"])*m["n"]*E*E/(M*gamma(300))
    rows = []
    for T in sorted(m["meas"]):
        model = m["rho0"] + g2*gamma(T)*M/(m["n"]*E*E)
        rows.append({"T": T, "model": float(f"{model:.3e}"),
                     "meas": float(f"{m['meas'][T]:.3e}"),
                     "ratio": round(float(model/m["meas"][T]),3)})
    out[name] = {"jid": m["jid"], "g2": float(f"{g2:.3e}"), "rows": rows,
                 "wlog_a2F": round(float(r.get("wlog") or 0),1)}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
