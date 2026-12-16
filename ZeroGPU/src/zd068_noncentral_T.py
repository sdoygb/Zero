#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd068_noncentral_T.py — 把「非中心态」读成晶格热振动幅度 u(T)（质量来自相位偏离，
振动的零点+热成分随 T 变），算每种材料在 Tc 处的 u(Tc)/a，看它是否是一个普适门槛。"""
import json, os, statistics
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd068_noncentral_T.json")
MASS = {"H":1.008,"B":10.811,"C":12.011,"N":14.007,"O":15.999,"Al":26.982,"Si":28.085,
"S":32.06,"Sc":44.956,"Ti":47.867,"V":50.942,"Cr":52.0,"Mn":54.938,"Fe":55.845,
"Co":58.933,"Ni":58.693,"Cu":63.546,"Zn":65.38,"Ga":69.723,"Ge":72.63,"As":74.922,
"Se":78.971,"Zr":91.224,"Nb":92.906,"Mo":95.95,"Ru":101.07,"Rh":102.906,"Pd":106.42,
"Ag":107.868,"Cd":112.414,"In":114.818,"Sn":118.71,"Sb":121.76,"Te":127.6,"La":138.905,
"Hf":178.49,"Ta":180.948,"W":183.84,"Re":186.207,"Os":190.23,"Ir":192.217,"Pt":195.084,
"Au":196.967,"Hg":200.592,"Tl":204.38,"Pb":207.2,"Bi":208.98,"Mg":24.305,"Ca":40.078,
"Sr":87.62,"Ba":137.327,"Y":88.906,"Cs":132.905,"K":39.098,"Na":22.99,"Li":6.94,"Be":9.012}
HBAR = 1.054571817e-34; KB = 1.380649e-23; AMU = 1.66053906660e-27

pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}

def u2(T, Theta, M):
    xmax = Theta / T
    xs = np.linspace(1e-9, xmax, 400)
    integ = np.trapezoid(xs / (np.expm1(xs)), xs)
    return 3*HBAR**2/(M*KB*Theta) * (0.25 + (T/Theta)**2 * integ)

recs = []
for p in pairs:
    j = jarvis.get(p["jid"])
    if not j: continue
    at = j.get("atoms")
    if not isinstance(at, dict): continue
    abc = at.get("abc") or [0,0,0]
    els = at["elements"]
    M = statistics.mean([MASS.get(e,1) for e in els]) * AMU
    a = float(abc[0]) * 1e-10 if abc and abc[0] else 0
    Theta = float(p.get("wlog") or 0)  # ω_log 当 Debye 温度的代理（K）
    if a <= 0 or Theta <= 0: continue
    Tc = float(p["Tc_exp"])
    u = np.sqrt(u2(Tc, Theta, M))
    recs.append({"f": p["formula"], "a_A": round(a*1e10,3), "Theta_K": round(Theta,1),
                 "M_amu": round(M/AMU,1), "Tc": Tc, "u_Tc_A": round(u*1e10,5),
                 "u_over_a": round(u/a,5), "lam": p["lam"]})

vals = np.array([r["u_over_a"] for r in recs])
out = {"meta": {"n": len(recs), "median": round(float(np.median(vals)),5),
                "iqr": [round(float(x),5) for x in np.percentile(vals,[25,75])],
                "range": [round(float(vals.min()),5), round(float(vals.max()),5)],
                "note": "u(Tc)/a；u 为 Debye 热位移（零点+热），Theta=ω_log"},
       "top": sorted(recs, key=lambda z: -z["u_over_a"])[:8],
       "bottom": sorted(recs, key=lambda z: z["u_over_a"])[:8]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
