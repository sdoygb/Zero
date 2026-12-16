#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd059_eccentricity.py — 分层图的「偏心」：材料结构图（原子+键）的 eccentricity
与非中心度，和 JARVIS λ / 实测 Tc 的相关。"""
import json, os, statistics
import numpy as np
import networkx as nx

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd059_eccentricity.json")
RAD = {"H":0.31,"He":0.28,"Li":1.28,"Be":0.96,"B":0.84,"C":0.76,"N":0.71,"O":0.66,"F":0.57,
"Ne":0.58,"Na":1.66,"Mg":1.41,"Al":1.21,"Si":1.11,"P":1.07,"S":1.05,"Cl":1.02,"Ar":1.06,
"K":2.03,"Ca":1.76,"Sc":1.70,"Ti":1.60,"V":1.53,"Cr":1.39,"Mn":1.39,"Fe":1.32,"Co":1.26,
"Ni":1.24,"Cu":1.32,"Zn":1.22,"Ga":1.22,"Ge":1.20,"As":1.19,"Se":1.20,"Br":1.20,"Kr":1.16,
"Rb":2.20,"Sr":1.95,"Y":1.90,"Zr":1.75,"Nb":1.64,"Mo":1.54,"Tc":1.47,"Ru":1.46,"Rh":1.42,
"Pd":1.39,"Ag":1.45,"Cd":1.44,"In":1.42,"Sn":1.39,"Sb":1.39,"Te":1.38,"I":1.39,"Xe":1.40,
"Cs":2.44,"Ba":2.15,"La":2.07,"Ce":2.04,"Pr":2.03,"Nd":2.01,"Pm":1.99,"Sm":1.98,"Eu":1.98,
"Gd":1.96,"Tb":1.94,"Dy":1.92,"Ho":1.92,"Er":1.89,"Tm":1.90,"Yb":1.87,"Lu":1.87,"Hf":1.75,
"Ta":1.70,"W":1.62,"Re":1.51,"Os":1.44,"Ir":1.41,"Pt":1.36,"Au":1.36,"Hg":1.32,"Tl":1.45,
"Pb":1.46,"Bi":1.48,"Po":1.40,"At":1.50,"Rn":1.50,"Fr":2.60,"Ra":2.21,"Ac":2.15,"Th":2.06,
"Pa":2.00,"U":1.96,"Np":1.90,"Pu":1.87,"Am":1.80,"Cm":1.69}

pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging/材料库/jarvis_epc_data_figshare_1058.json")))}
recs = []
for p in pairs:
    j = jarvis.get(p["jid"])
    if not j: continue
    at = j.get("atoms"); 
    if not isinstance(at, dict): continue
    lat = np.array(at["lattice_mat"], float); cart = np.array(at["coords"], float)
    els = at["elements"]; n = len(els)
    G = nx.Graph(); G.add_nodes_from(range(n))
    for i in range(n):
        for k in range(i + 1, n):
            r = 1.25 * (RAD.get(els[i], 1.5) + RAD.get(els[k], 1.5))
            if np.linalg.norm(cart[i] - cart[k]) <= r: G.add_edge(i, k)
    if not nx.is_connected(G): continue
    ecc = nx.eccentricity(G); dia = nx.diameter(G)
    r = [ecc[i] for i in range(n)]
    recs.append({"jid": p["jid"], "f": p["formula"], "lam": p["lam"], "Tc": p["Tc_exp"],
                 "ecc": max(r), "diam": dia, "avg": statistics.mean(r),
                 "spread": max(r) - min(r), "n": n})

def corr(key, target="loglam"):
    x = np.array([r[key] for r in recs])
    y = np.log(np.array([r["lam"] if target == "loglam" else r["Tc"] for r in recs]))
    return round(float(np.corrcoef(x, y)[0, 1]), 3)
out = {"meta": {"n": len(recs), "note": "结构图 eccentricity/直径；lam JARVIS；Tc 实测"},
       "corr": {f"{k}_vs_{t}": corr(k, t) for k in ("ecc", "diam", "avg", "spread")
                for t in ("loglam", "logtc")},
       "top_ecc": sorted([{"f": r["f"], "ecc": r["ecc"], "lam": r["lam"], "Tc": r["Tc"]}
                          for r in recs], key=lambda z: -z["ecc"])[:10]}
json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
