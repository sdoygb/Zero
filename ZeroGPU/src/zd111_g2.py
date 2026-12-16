#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd111_g2.py — 缺口①：从 Zc035 的 λ=C(D/t)² 与 Zc036 的 D/t=2p 反解 g²，
与 JARVIS 的 λ 对照；给出每材料的 g² 标定。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd111_g2.json")
RAD = {"B":0.84,"C":0.76,"N":0.71,"O":0.66,"Al":1.21,"Si":1.11,"P":1.07,"S":1.05,
"Sc":1.70,"Ti":1.60,"V":1.53,"Cr":1.39,"Mn":1.39,"Fe":1.32,"Co":1.26,"Ni":1.24,
"Cu":1.32,"Zn":1.22,"Ga":1.22,"Ge":1.20,"As":1.19,"Se":1.20,"Zr":1.75,"Nb":1.64,
"Mo":1.54,"Ru":1.46,"Rh":1.42,"Pd":1.39,"Ag":1.45,"Cd":1.44,"In":1.42,"Sn":1.39,
"Sb":1.39,"Te":1.38,"La":2.07,"Hf":1.75,"Ta":1.70,"W":1.62,"Re":1.51,"Os":1.44,
"Ir":1.41,"Pt":1.36,"Au":1.36,"Hg":1.32,"Tl":1.45,"Pb":1.46,"Bi":1.48,"Mg":1.41,
"Ca":1.76,"Sr":1.95,"Ba":2.15,"Y":1.90,"Cs":2.44,"K":2.03,"Na":1.66,"Li":1.28,"Be":0.96}

pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}

def dt(jid):
    at = jarvis[jid]["atoms"]
    lat = np.array(at["lattice_mat"], float); cart = np.array(at["coords"], float)
    els = at["elements"]; n = len(els)
    bonds = []
    for i in range(n):
        for j in range(i+1, n):
            best = 1e9
            for sx in (-1,0,1):
                for sy in (-1,0,1):
                    for sz in (-1,0,1):
                        v = cart[i]-cart[j] + np.array([sx,sy,sz]) @ lat
                        best = min(best, np.linalg.norm(v))
            if best < 1.25*(RAD.get(els[i],1.5)+RAD.get(els[j],1.5)):
                bonds.append((i,j))
    if not bonds: return None
    H = np.zeros((n,n))
    for i in range(n): H[i,i] = 0.0
    for i,j in bonds: H[i,j]=H[j,i]=-1.0
    w,v = np.linalg.eigh(H)
    P = 2*v[:,:n//2] @ v[:,:n//2].T
    p = np.array([2*P[i,j] for i,j in bonds])
    return 2*p  # D/t = 2p

rows = []
for p in pairs:
    z = dt(p["jid"])
    if z is None: continue
    dtm = float(np.mean(z))
    lam_j = p["lam"]
    C = lam_j/(dtm**2) if dtm > 0 else None
    rows.append({"f": p["formula"], "D_over_t": round(dtm,4), "lambda_jarvis": lam_j,
                 "C_required": round(C,2) if C else None})
Cs = np.array([r["C_required"] for r in rows if r["C_required"]])
out = {"meta": {"n": len(rows), "C_median": round(float(np.median(Cs)),2),
                "C_iqr": [round(float(x),2) for x in np.percentile(Cs,[25,75])],
                "note": "λ_JARVIS=C(D/t)²；C 即反解常数"}, "sample": rows[:8]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
