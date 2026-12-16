#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd116_multi.py — 缺口①：二维回归 log λ = a + b log ω_log + c log N(0)，
看 R² 能否从 0.779 提升。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd116_multi.json")
VAL = {"B":3,"C":4,"N":5,"O":6,"Al":3,"Si":4,"P":5,"S":6,"Sc":3,"Ti":4,"V":5,"Cr":6,
"Mn":7,"Fe":8,"Co":9,"Ni":10,"Cu":11,"Zn":12,"Ga":3,"Ge":4,"As":5,"Se":6,"Zr":4,
"Nb":5,"Mo":6,"Ru":8,"Rh":9,"Pd":10,"Ag":11,"Cd":12,"In":3,"Sn":4,"Sb":5,"Te":6,
"La":3,"Hf":4,"Ta":5,"W":6,"Re":7,"Os":8,"Ir":9,"Pt":10,"Au":11,"Hg":12,"Tl":3,
"Pb":4,"Bi":5,"Mg":2,"Ca":2,"Sr":2,"Ba":2,"Y":3,"Cs":1,"K":1,"Na":1,"Li":1,"Be":2}
pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}

def n0(jid):
    at = jarvis[jid]["atoms"]
    lat = np.array(at["lattice_mat"], float)
    V = abs(np.linalg.det(lat))*1e-30
    ne = sum(VAL.get(e,0) for e in at["elements"]); ncar = ne/V
    hbar = 1.054571817e-34; me = 9.1093837015e-31
    kF = (3*np.pi**2*ncar)**(1/3)
    return me*kF/(np.pi**2*hbar**2)

rows = []
for p in pairs:
    if p["lam"] <= 0 or p["wlog"] <= 0: continue
    try: rows.append((p["formula"], np.log(p["wlog"]), np.log(n0(p["jid"])), np.log(p["lam"])))
    except Exception: pass
X = np.array([[r[1], r[2]] for r in rows]); y = np.array([r[3] for r in rows])
A = np.column_stack([np.ones(len(X)), X])
coef, *_ = np.linalg.lstsq(A, y, rcond=None)
pred = A @ coef
r2 = 1 - np.sum((y-pred)**2)/np.sum((y-y.mean())**2)
out = {"meta": {"n": len(rows), "coef": [round(float(c),3) for c in coef],
                "R2": round(float(r2),3), "note": "log λ = a + b log ω_log + c log N(0)"}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
