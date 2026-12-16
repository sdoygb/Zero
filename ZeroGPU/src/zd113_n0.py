#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd113_n0.py — 缺口①/③：λ 与 N(0)、ω_log 的关系。
N(0) 用自由电子估计（由元素价电子与晶格常数给），看 λ 的主变量是谁。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd113_n0.json")
RAD = {"B":0.84,"C":0.76,"N":0.71,"O":0.66,"Al":1.21,"Si":1.11,"P":1.07,"S":1.05,
"Sc":1.70,"Ti":1.60,"V":1.53,"Cr":1.39,"Mn":1.39,"Fe":1.32,"Co":1.26,"Ni":1.24,
"Cu":1.32,"Zn":1.22,"Ga":1.22,"Ge":1.20,"As":1.19,"Se":1.20,"Zr":1.75,"Nb":1.64,
"Mo":1.54,"Ru":1.46,"Rh":1.42,"Pd":1.39,"Ag":1.45,"Cd":1.44,"In":1.42,"Sn":1.39,
"Sb":1.39,"Te":1.38,"La":2.07,"Hf":1.75,"Ta":1.70,"W":1.62,"Re":1.51,"Os":1.44,
"Ir":1.41,"Pt":1.36,"Au":1.36,"Hg":1.32,"Tl":1.45,"Pb":1.46,"Bi":1.48,"Mg":1.41,
"Ca":1.76,"Sr":1.95,"Ba":2.15,"Y":1.90,"Cs":2.44,"K":2.03,"Na":1.66,"Li":1.28,"Be":0.96}
VAL = {"B":3,"C":4,"N":5,"O":6,"Al":3,"Si":4,"P":5,"S":6,"Sc":3,"Ti":4,"V":5,"Cr":6,
"Mn":7,"Fe":8,"Co":9,"Ni":10,"Cu":11,"Zn":12,"Ga":3,"Ge":4,"As":5,"Se":6,"Zr":4,
"Nb":5,"Mo":6,"Ru":8,"Rh":9,"Pd":10,"Ag":11,"Cd":12,"In":3,"Sn":4,"Sb":5,"Te":6,
"La":3,"Hf":4,"Ta":5,"W":6,"Re":7,"Os":8,"Ir":9,"Pt":10,"Au":11,"Hg":12,"Tl":3,
"Pb":4,"Bi":5,"Mg":2,"Ca":2,"Sr":2,"Ba":2,"Y":3,"Cs":1,"K":1,"Na":1,"Li":1,"Be":2}
pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}

def n0_est(jid):
    at = jarvis[jid]["atoms"]
    lat = np.array(at["lattice_mat"], float)
    V = abs(np.linalg.det(lat)) * 1e-30  # m^3
    els = at["elements"]; n = len(els)
    ne = sum(VAL.get(e, 0) for e in els)
    ncar = ne / V  # per m^3
    # 自由电子 N(0) = m k_F / (π² ħ²)
    hbar = 1.054571817e-34; me = 9.1093837015e-31
    kF = (3*np.pi**2 * ncar)**(1/3)
    return float(me*kF/(np.pi**2*hbar**2)), float(ncar)

rows = []
for p in pairs:
    z = n0_est(p["jid"])
    if z is None: continue
    N0, ncar = z
    rows.append({"f": p["formula"], "N0": N0, "n": ncar, "lam": p["lam"],
                 "wlog": p["wlog"]})
N0 = np.array([r["N0"] for r in rows]); lam = np.array([r["lam"] for r in rows])
wl = np.array([r["wlog"] for r in rows]); nn = np.array([r["n"] for r in rows])
def corr(a, b):
    m = np.isfinite(a) & np.isfinite(b) & (b > 0)
    return round(float(np.corrcoef(a[m], np.log(b[m]))[0,1]),3) if m.sum() > 5 else None
sample = []
for r in rows[:6]:
    sample.append({"f": r["f"], "N0": round(float(r["N0"]),4), "wlog": r["wlog"], "lam": r["lam"]})
out = {"meta": {"n": len(rows), "corr_N0": corr(N0, lam), "corr_wlog": corr(wl, lam),
                "corr_n": corr(nn, lam), "note": "λ 与 N(0)、ω_log、n 的相关（对数）"},
       "sample": sample}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
