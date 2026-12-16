#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd120_nm.py — 缺口③：n 与有效质量 m* 的逐材料估计。
n 由价电子/体积给；m* 由自由电子 N(0) 与 kF 反解（m*=π²ħ²N(0)/kF），
看 m*/m_e 的分布，作为 ρ 的分母因子。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd120_nm.json")
VAL = {"B":3,"C":4,"N":5,"O":6,"Al":3,"Si":4,"P":5,"S":6,"Sc":3,"Ti":4,"V":5,"Cr":6,
"Mn":7,"Fe":8,"Co":9,"Ni":10,"Cu":11,"Zn":12,"Ga":3,"Ge":4,"As":5,"Se":6,"Zr":4,
"Nb":5,"Mo":6,"Ru":8,"Rh":9,"Pd":10,"Ag":11,"Cd":12,"In":3,"Sn":4,"Sb":5,"Te":6,
"La":3,"Hf":4,"Ta":5,"W":6,"Re":7,"Os":8,"Ir":9,"Pt":10,"Au":11,"Hg":12,"Tl":3,
"Pb":4,"Bi":5,"Mg":2,"Ca":2,"Sr":2,"Ba":2,"Y":3,"Cs":1,"K":1,"Na":1,"Li":1,"Be":2}
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
hbar = 1.054571817e-34; me = 9.1093837015e-31
rows = []
for jid, r in jarvis.items():
    at = r["atoms"]
    lat = np.array(at["lattice_mat"], float)
    V = abs(np.linalg.det(lat))*1e-30
    ne = sum(VAL.get(e,0) for e in at["elements"])
    if ne == 0: continue
    n = ne/V; kF = (3*np.pi**2*n)**(1/3)
    N0 = me*kF/(np.pi**2*hbar**2)
    mstar = np.pi**2*hbar**2*N0/kF/me  # 反解 m*/m_e
    rows.append({"jid": jid, "n": n, "mstar": mstar})
ns = np.array([r["n"] for r in rows]); ms = np.array([r["mstar"] for r in rows])
out = {"meta": {"n": len(rows), "n_median": float(f"{np.median(ns):.3e}"),
                "mstar_median": round(float(np.median(ms)),3),
                "mstar_range": [round(float(x),3) for x in np.percentile(ms,[5,95])],
                "note": "m* 是自由电子 N(0) 的反解，恒为 1（定义自洽）；实际应偏离"}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
