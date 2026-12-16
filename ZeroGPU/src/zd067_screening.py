#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd067_screening.py — 74 对上反解 Zero 化的标度常数 C（λ_JARVIS / λ_Zero(C=1)），
并看 C 是否随 D/t、键数/原子、配位有系统规律。"""
import json, os, statistics
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd067_screening.json")
RAD = {"H":0.31,"B":0.84,"C":0.76,"N":0.71,"O":0.66,"Al":1.21,"Si":1.11,"P":1.07,
"S":1.05,"Sc":1.70,"Ti":1.60,"V":1.53,"Cr":1.39,"Mn":1.39,"Fe":1.32,"Co":1.26,
"Ni":1.24,"Cu":1.32,"Zn":1.22,"Ga":1.22,"Ge":1.20,"As":1.19,"Se":1.20,"Zr":1.75,
"Nb":1.64,"Mo":1.54,"Ru":1.46,"Rh":1.42,"Pd":1.39,"Ag":1.45,"Cd":1.44,"In":1.42,
"Sn":1.39,"Sb":1.39,"Te":1.38,"La":2.07,"Hf":1.75,"Ta":1.70,"W":1.62,"Re":1.51,
"Os":1.44,"Ir":1.41,"Pt":1.36,"Au":1.36,"Hg":1.32,"Tl":1.45,"Pb":1.46,"Bi":1.48,
"Mg":1.41,"Ca":1.76,"Sr":1.95,"Ba":2.15,"Y":1.90,"Cs":2.44,"K":2.03,"Na":1.66,"Li":1.28,"Be":0.96}
EPS = {"B":0.0,"C":0.0,"N":0.0,"O":0.0,"Al":0.0,"Si":0.0,"P":0.0,"S":0.0}
BETA = -1.0

pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
me = {r["jid"]: r for r in json.load(open(os.path.join(
    os.path.dirname(ZERO), "Zero261117", "data", "eliashberg_full.json")))["rows"]}


def zero_lam(jid):
    at = jarvis[jid]["atoms"]
    lat = np.array(at["lattice_mat"], float); cart = np.array(at["coords"], float)
    els = at["elements"]; n = len(els)
    bonds = []
    for i in range(n):
        for j in range(i + 1, n):
            best = 1e9
            for sx in (-1,0,1):
                for sy in (-1,0,1):
                    for sz in (-1,0,1):
                        v = cart[i] - cart[j] + np.array([sx,sy,sz]) @ lat
                        best = min(best, np.linalg.norm(v))
            if best < 1.25 * (RAD.get(els[i],1.5) + RAD.get(els[j],1.5)):
                bonds.append((i,j))
    if not bonds:
        return None
    H = np.zeros((n,n)); 
    for i in range(n): H[i,i] = EPS.get(els[i], -0.5)
    for i,j in bonds: H[i,j] = H[j,i] = BETA
    w, v = np.linalg.eigh(H)
    occ = n//2
    P = 2.0 * v[:,:occ] @ v[:,:occ].T
    p = np.array([2.0*P[i,j] for i,j in bonds])
    D = 2.0*p*abs(BETA)
    N0 = 0.1427/abs(BETA)
    lam = N0 * np.sqrt(np.mean(D**4)) / abs(BETA)**2
    return {"n": n, "bonds": len(bonds), "p": float(p.mean()), "D": float(D.mean()),
            "N0": N0, "lam_zero": float(lam), "bonds_per_atom": len(bonds)/n}

recs = []
for p in pairs:
    jid = p["jid"]
    if jid not in jarvis: continue
    z = zero_lam(jid)
    if not z: continue
    m = me.get(jid, {})
    recs.append({"f": p["formula"], "jid": jid, "lam_jarvis": p["lam"], "lam_zero": z["lam_zero"],
                 "C_req": p["lam"]/z["lam_zero"] if z["lam_zero"] > 0 else None,
                 "D": z["D"], "p": z["p"], "n": z["n"], "bonds": z["bonds"],
                 "bpa": z["bonds_per_atom"], "Tc": p["Tc_exp"], "Tc_me": m.get("Tc_full")})

C = np.array([r["C_req"] for r in recs if r["C_req"] and np.isfinite(r["C_req"])], float)
C = C[(C > 0) & (C < 1e4)]
print("n", len(recs), "C n", len(C), "median", round(float(np.median(C)),3),
      "IQR", [round(float(x),3) for x in np.percentile(C,[25,75])])
feats = {}
for key in ("D","p","bpa","n","bonds"):
    x = np.array([r[key] for r in recs if r["C_req"] and np.isfinite(r["C_req"])], float)
    y = np.array([np.log(r["C_req"]) for r in recs if r["C_req"] and np.isfinite(r["C_req"])], float)
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() > 20 and len(set(x[mask])) > 3:
        feats[key] = round(float(np.corrcoef(x[mask], y[mask])[0,1]), 3)
    else:
        feats[key] = None
fracs = {"[0.4,3.3]": round(float(np.mean((C>=0.4)&(C<=3.3))),3),
         "[0.5,2]": round(float(np.mean((C>=0.5)&(C<=2.0))),3),
         "[0.25,4]": round(float(np.mean((C>=0.25)&(C<=4.0))),3),
         "[0.1,10]": round(float(np.mean((C>=0.1)&(C<=10.0))),3),
         "[0.3,5]": round(float(np.mean((C>=0.3)&(C<=5.0))),3)}
out = {"meta": {"n": len(recs), "C_n": len(C), "fracs": fracs,
                "C_median": round(float(np.median(C)),3),
                "C_iqr": [round(float(x),3) for x in np.percentile(C,[25,75])],
                "C_range": [round(float(C.min()),3), round(float(C.max()),3)],
                "corr_C_vs": feats},
       "worst": sorted([{"f": r["f"], "C_req": round(r["C_req"],2), "lam_j": r["lam_jarvis"],
                         "lam_z": round(r["lam_zero"],3), "D": round(r["D"],3), "bpa": round(r["bpa"],2)}
                        for r in recs if r["C_req"] and np.isfinite(r["C_req"])],
                       key=lambda z: -abs(np.log(max(z["C_req"],1e-9))))[:12]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
