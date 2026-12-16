#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd075_eta_material.py — 把「非中心态」落成每个材料自己的 d 电子数偏离，
检验材料间 η 不同（Cu/Fe/CuO2 各异），而不是统一的 1/3。"""
import json, os, re, statistics
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd075_eta_material.json")
# d 电子数（中性原子；O 取 0；主族取 0）
D = {"Sc":1,"Ti":2,"V":3,"Cr":4,"Mn":5,"Fe":6,"Co":7,"Ni":8,"Cu":10,"Zn":10,
"Y":1,"Zr":2,"Nb":4,"Mo":5,"Tc":6,"Ru":7,"Rh":8,"Pd":10,"Ag":10,
"La":1,"Hf":2,"Ta":3,"W":4,"Re":5,"Os":6,"Ir":7,"Pt":9,"Au":10,
"B":0,"C":0,"N":0,"O":0,"Al":0,"Si":0,"P":0,"S":0,"H":0,"F":0,"Cl":0,
"Li":0,"Be":0,"Na":0,"Mg":0,"K":0,"Ca":0,"Sr":0,"Ba":0,"Cs":0,
"Ga":0,"Ge":0,"As":0,"Se":0,"In":0,"Sn":0,"Sb":0,"Te":0,"Tl":0,"Pb":0,"Bi":0}

def comp(f):
    d = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", f or ""):
        d[el] = d.get(el, 0.0) + (float(n) if n else 1.0)
    return d

pairs = json.load(open(os.path.join(ZERO, "_staging", "实验Tc_匹配.json")))["pairs"]
me = {r["jid"]: r for r in json.load(open(os.path.join(
    os.path.dirname(ZERO), "Zero261117", "data", "eliashberg_full.json")))["rows"]}

recs = []
for p in pairs:
    d = comp(p["formula"])
    tot = sum(d.values()) or 1
    nd = sum(D.get(e,0)*n for e,n in d.items())/tot
    # 非中心态：d 电子偏离半满的比例（半满=5）
    eta = abs(nd-5.0)/5.0
    recs.append({"f":p["formula"],"nd":round(nd,3),"eta":round(eta,3),
                 "lam":p["lam"],"Tc":p["Tc_exp"],
                 "Tc_me": me.get(p["jid"],{}).get("Tc_full")})
vals = np.array([r["eta"] for r in recs]); lam = np.array([r["lam"] for r in recs])
tc = np.array([r["Tc"] for r in recs])
corr_lam = round(float(np.corrcoef(vals, np.log(lam))[0,1]),3) if len(vals)>10 else None
corr_tc = round(float(np.corrcoef(vals, np.log(tc))[0,1]),3) if len(vals)>10 else None
out = {"meta":{"n":len(recs),"eta_median":round(float(np.median(vals)),3),
               "eta_iqr":[round(float(x),3) for x in np.percentile(vals,[25,75])],
               "eta_range":[round(float(vals.min()),3),round(float(vals.max()),3)],
               "corr_eta_loglam":corr_lam,"corr_eta_logtc":corr_tc,
               "note":"η=|n_d−5|/5；Cu d10→η=1、Fe d6→η=0.2、CuO2 的 Cu d9 附近 η≈0.2"},
       "by_eta": sorted(recs, key=lambda z:z["eta"])[:6] + sorted(recs, key=lambda z:-z["eta"])[:6]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
