#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd066_multi_orbital.py — 多轨道 Hückel（sp / sd）的 Zero 化：s+p 或 s+d 轨道，
键级按轨道对求和，检验 C 的 IQR 是否比单轨道收窄。"""
import json, os, statistics
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd066_multi_orbital.json")
RAD = {"H":0.31,"B":0.84,"C":0.76,"N":0.71,"O":0.66,"Al":1.21,"Si":1.11,"P":1.07,
"S":1.05,"Sc":1.70,"Ti":1.60,"V":1.53,"Cr":1.39,"Mn":1.39,"Fe":1.32,"Co":1.26,
"Ni":1.24,"Cu":1.32,"Zn":1.22,"Ga":1.22,"Ge":1.20,"As":1.19,"Se":1.20,"Zr":1.75,
"Nb":1.64,"Mo":1.54,"Ru":1.46,"Rh":1.42,"Pd":1.39,"Ag":1.45,"Cd":1.44,"In":1.42,
"Sn":1.39,"Sb":1.39,"Te":1.38,"La":2.07,"Hf":1.75,"Ta":1.70,"W":1.62,"Re":1.51,
"Os":1.44,"Ir":1.41,"Pt":1.36,"Au":1.36,"Hg":1.32,"Tl":1.45,"Pb":1.46,"Bi":1.48,
"Mg":1.41,"Ca":1.76,"Sr":1.95,"Ba":2.15,"Y":1.90,"Cs":2.44,"K":2.03,"Na":1.66,"Li":1.28,"Be":0.96}
# s+p for main group, s+d for transition; number of orbitals
ORB = {"H":1,"B":4,"C":4,"N":4,"O":4,"Al":4,"Si":4,"P":4,"S":4,
"Sc":6,"Ti":6,"V":6,"Cr":6,"Mn":6,"Fe":6,"Co":6,"Ni":6,"Cu":11,"Zn":6,
"Ga":4,"Ge":4,"As":4,"Se":4,"Zr":6,"Nb":6,"Mo":6,"Ru":6,"Rh":6,"Pd":6,
"Ag":11,"Cd":6,"In":4,"Sn":4,"Sb":4,"Te":4,"La":6,"Hf":6,"Ta":6,"W":6,
"Re":6,"Os":6,"Ir":6,"Pt":6,"Au":11,"Hg":6,"Tl":4,"Pb":4,"Bi":4,
"Mg":4,"Ca":4,"Sr":4,"Ba":4,"Y":6,"Cs":4,"K":4,"Na":4,"Li":4,"Be":4}
EPS = {"s":-5.0,"p":-2.0,"d":-1.0}
BETA = -1.0

pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}

def multi(jid):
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
    orb = [ORB.get(e,4) for e in els]
    off = [0]
    for o in orb: off.append(off[-1]+o)
    N = off[-1]
    H = np.zeros((N,N))
    for i,o in enumerate(orb):
        base = off[i]
        for k in range(o):
            lab = "s" if k == 0 else ("p" if k <= 3 else "d")
            H[base+k, base+k] = EPS.get(lab, -1.0)
    for i,j in bonds:
        for a in range(orb[i]):
            for b in range(orb[j]):
                H[off[i]+a, off[j]+b] = BETA
                H[off[j]+b, off[i]+a] = BETA
    w, v = np.linalg.eigh(H)
    occ = N//2
    P = 2.0 * v[:, :occ] @ v[:, :occ].T
    p = []
    for i,j in bonds:
        s = 0.0
        for a in range(orb[i]):
            for b in range(orb[j]):
                s += P[off[i]+a, off[j]+b]
        p.append(s)
    p = np.array(p)
    D = 2.0*p*abs(BETA)
    N0 = 0.1427/abs(BETA)
    lam = N0*np.mean(D**2)/abs(BETA)**2
    return {"n":n,"bonds":len(bonds),"p":float(p.mean()),"D":float(D.mean()),
            "lam":float(lam),"N":N,"bpa":len(bonds)/n}

recs = []
for p in pairs:
    jid = p["jid"]
    if jid not in jarvis: continue
    z = multi(jid)
    if not z: continue
    recs.append({"f":p["formula"],"jid":jid,"lam_j":p["lam"],"lam_z":z["lam"],
                 "C": p["lam"]/z["lam"] if z["lam"]>0 else None,
                 "D":z["D"],"p":z["p"],"n":z["n"],"N":z["N"],"bpa":z["bpa"]})
C = np.array([r["C"] for r in recs if r["C"] and np.isfinite(r["C"])], float)
C = C[(C>0)&(C<1e4)]
out = {"meta":{"n":len(recs),"C_n":len(C),"C_median":round(float(np.median(C)),3),
               "C_iqr":[round(float(x),3) for x in np.percentile(C,[25,75])],
               "C_range":[round(float(C.min()),3),round(float(C.max()),3)],
               "corr_bpa":round(float(np.corrcoef(
                   [r["bpa"] for r in recs if r["C"] and np.isfinite(r["C"])],
                   [np.log(r["C"]) for r in recs if r["C"] and np.isfinite(r["C"])])[0,1]),3)},
       "worst":sorted([{"f":r["f"],"C":round(r["C"],2),"lam_j":r["lam_j"],
                        "lam_z":round(r["lam_z"],3),"D":round(r["D"],3)} for r in recs
                       if r["C"] and np.isfinite(r["C"])], key=lambda z:-abs(np.log(max(z["C"],1e-9))))[:10]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
