#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd112_orbital_dt.py — 缺口①：D/t 的 s/p/d 轨道分辨。
s/p 组用 4 轨道（s+3p），d 组用 5 轨道，分别算键级与 D/t，
看 λ 能否写成 C_sp(D_sp/t)² + C_d(D_d/t)²。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd112_orbital_dt.json")
RAD = {"B":0.84,"C":0.76,"N":0.71,"O":0.66,"Al":1.21,"Si":1.11,"P":1.07,"S":1.05,
"Sc":1.70,"Ti":1.60,"V":1.53,"Cr":1.39,"Mn":1.39,"Fe":1.32,"Co":1.26,"Ni":1.24,
"Cu":1.32,"Zn":1.22,"Ga":1.22,"Ge":1.20,"As":1.19,"Se":1.20,"Zr":1.75,"Nb":1.64,
"Mo":1.54,"Ru":1.46,"Rh":1.42,"Pd":1.39,"Ag":1.45,"Cd":1.44,"In":1.42,"Sn":1.39,
"Sb":1.39,"Te":1.38,"La":2.07,"Hf":1.75,"Ta":1.70,"W":1.62,"Re":1.51,"Os":1.44,
"Ir":1.41,"Pt":1.36,"Au":1.36,"Hg":1.32,"Tl":1.45,"Pb":1.46,"Bi":1.48,"Mg":1.41,
"Ca":1.76,"Sr":1.95,"Ba":2.15,"Y":1.90,"Cs":2.44,"K":2.03,"Na":1.66,"Li":1.28,"Be":0.96}
D_ELEM = {"Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Y","Zr","Nb","Mo","Tc",
"Ru","Rh","Pd","Ag","La","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg"}
pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}

def orb_dt(jid):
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
    # 两组：s/p（4 轨道）与 d（5 轨道），只对含 d 元素的键算 d 组
    orb = [4 if not (els[i] in D_ELEM) else 4 for i in range(n)]  # 简化：主族 4，过渡 6
    norb = []
    for e in els:
        norb.append(6 if e in D_ELEM else 4)
    N = sum(norb); off = [0]
    for o in norb: off.append(off[-1]+o)
    H = np.zeros((N,N))
    for i,j in bonds:
        for a in range(norb[i]):
            for b in range(norb[j]):
                H[off[i]+a, off[j]+b] = H[off[j]+b, off[i]+a] = -1.0
    w,v = np.linalg.eigh(H)
    P = 2*v[:,:N//2] @ v[:,:N//2].T
    # 每组键级：同键内求和（按元素类型分 s/p 与 d 两类键）
    d_dt, sp_dt = [], []
    for i,j in bonds:
        p = sum(P[off[i]+a, off[j]+b] for a in range(norb[i]) for b in range(norb[j]))
        dt = 2*p
        if els[i] in D_ELEM or els[j] in D_ELEM:
            d_dt.append(dt)
        else:
            sp_dt.append(dt)
    return (float(np.mean(sp_dt)) if sp_dt else 0.0,
            float(np.mean(d_dt)) if d_dt else 0.0)

rows = []
for p in pairs:
    z = orb_dt(p["jid"])
    if z is None: continue
    sp, d = z
    rows.append({"f": p["formula"], "Dt_sp": round(sp,4), "Dt_d": round(d,4),
                 "lam": p["lam"]})
sp = np.array([r["Dt_sp"] for r in rows]); dd = np.array([r["Dt_d"] for r in rows])
lam = np.array([r["lam"] for r in rows])
out = {"meta": {"n": len(rows), "corr_sp": round(float(np.corrcoef(sp**2, lam)[0,1]),3),
                "corr_d": round(float(np.corrcoef(dd**2, lam)[0,1]),3),
                "note": "λ 与 (D_sp/t)²、(D_d/t)² 的相关"}, "sample": rows[:6]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
