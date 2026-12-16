#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd099_sp_fill.py — 主族/贵金属的 s+p 填充项：以 4 个 s/p 电子为半满参考，
让 Cu（4s1）与 Al（3s2p1）区分开。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd099_sp_fill.json")
# s+p 价电子数（中性原子）
SP = {"H":1,"B":3,"C":4,"N":5,"O":6,"Al":3,"Si":4,"P":5,"S":6,
"Cu":1,"Ag":1,"Au":1,"Zn":2,"Cd":2,"Hg":2,"Li":1,"Na":1,"K":1,
"Be":2,"Mg":2,"Ca":2,"Ga":3,"In":3,"Tl":3,"Ge":4,"Sn":4,"Pb":4,
"As":5,"Sb":5,"Bi":5,"Se":6,"Te":6}
rows = []
for el, n in SP.items():
    eta = abs(n-4)/4.0
    rows.append({"el": el, "sp_ve": n, "eta_fill_sp": round(eta,3)})
# 只打印重点
focus = [r for r in rows if r["el"] in ("Cu","Al","Fe","H","Na","C","O")]
out = {"meta": {"reference": "s+p 半满 = 4 电子", "note": "η_fill(s/p)=|n_sp-4|/4"},
       "focus": focus}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
