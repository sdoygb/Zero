#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd133_g2_dt.py — 缺口①：反解的 g² 相对值与 D/t 的相关。
若 g²∝(D/t)²，则 g² 与 (D/t)² 应高度相关；看实际是多少。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd133_g2_dt.json")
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
def feats(jid):
    at = jarvis[jid]["atoms"]; lat = np.array(at["lattice_mat"], float); cart = np.array(at["coords"], float)
    els = at["elements"]; n = len(els)
    V = abs(np.linalg.det(lat))*1e-30
    ne = sum(VAL.get(e,0) for e in els); ncar = ne/V
    hbar = 1.054571817e-34; me = 9.1093837015e-31
    kF = (3*np.pi**2*ncar)**(1/3); N0 = me*kF/(np.pi**2*hbar**2)
    bonds = []
    for i in range(n):
        for j in range(i+1,n):
            best = 1e9
            for sx in (-1,0,1):
                for sy in (-1,0,1):
                    for sz in (-1,0,1):
                        v = cart[i]-cart[j]+np.array([sx,sy,sz])@lat
                        best = min(best, np.linalg.norm(v))
            if best < 1.25*(RAD.get(els[i],1.5)+RAD.get(els[j],1.5)):
                bonds.append((i,j))
    if not bonds: return None
    H = np.zeros((n,n))
    for i,j in bonds: H[i,j]=H[j,i]=-1.0
    w,v = np.linalg.eigh(H)
    P = 2*v[:,:n//2]@v[:,:n//2].T
    p = np.array([2*P[i,j] for i,j in bonds]); Dt = float(2*p.mean())
    return N0, Dt
rows = []
for p in pairs:
    z = feats(p["jid"])
    if z is None or not p.get("lam") or p["lam"]<=0: continue
    N0, Dt = z
    g2 = p["lam"]*N0*1e-30
    rows.append({"f": p["formula"], "g2": g2, "Dt": Dt})
g2 = np.array([r["g2"] for r in rows]); dt = np.array([r["Dt"] for r in rows])
out = {"meta": {"n": len(rows),
                "corr_g2_Dt": round(float(np.corrcoef(g2, dt)[0,1]),3),
                "corr_g2_Dt2": round(float(np.corrcoef(g2, dt**2)[0,1]),3),
                "note": "g² vs D/t 与 (D/t)²"}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
