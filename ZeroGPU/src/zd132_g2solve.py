#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd132_g2solve.py — 缺口①：反解 g² = λ ω²/N(0)（无量纲），
看 g² 的分布与残差的关系。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd132_g2solve.json")
VAL = {"B":3,"C":4,"N":5,"O":6,"Al":3,"Si":4,"P":5,"S":6,"Sc":3,"Ti":4,"V":5,"Cr":6,
"Mn":7,"Fe":8,"Co":9,"Ni":10,"Cu":11,"Zn":12,"Ga":3,"Ge":4,"As":5,"Se":6,"Zr":4,
"Nb":5,"Mo":6,"Ru":8,"Rh":9,"Pd":10,"Ag":11,"Cd":12,"In":3,"Sn":4,"Sb":5,"Te":6,
"La":3,"Hf":4,"Ta":5,"W":6,"Re":7,"Os":8,"Ir":9,"Pt":10,"Au":11,"Hg":12,"Tl":3,
"Pb":4,"Bi":5,"Mg":2,"Ca":2,"Sr":2,"Ba":2,"Y":3,"Cs":1,"K":1,"Na":1,"Li":1,"Be":2}
pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
def n0(jid):
    at = jarvis[jid]["atoms"]; lat = np.array(at["lattice_mat"], float)
    V = abs(np.linalg.det(lat))*1e-30
    ne = sum(VAL.get(e,0) for e in at["elements"]); ncar = ne/V
    hbar = 1.054571817e-34; me = 9.1093837015e-31
    kF = (3*np.pi**2*ncar)**(1/3)
    return me*kF/(np.pi**2*hbar**2)
rows = []
for p in pairs:
    wl = p.get("wlog"); lam = p.get("lam")
    if not wl or wl <= 0 or not lam or lam <= 0: continue
    try: N0 = n0(p["jid"])
    except Exception: continue
    # 无量纲：g²/(N0 ω²) 用 λ = N0 g²/(M ω²) 反解 g²/ω²（N0 单位 1/J/m³，这里只看相对）
    g2 = lam*N0*1e-30  # 粗归一
    rows.append({"f": p["formula"], "lam": lam, "wlog": wl, "g2_rel": float(g2)})
arr = np.array([r["g2_rel"] for r in rows])
out = {"meta": {"n": len(rows), "median": float(f"{np.median(arr):.3e}"),
                "range": [float(f"{np.percentile(arr,5):.3e}"), float(f"{np.percentile(arr,95):.3e}")],
                "note": "g² 的相对值（归一化粗）——只看离散度"}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
