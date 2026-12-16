#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd060_structural_lambda.py — 74 对上检验「结构标度估的 λ」能否撑起 α²F 覆盖。
特征：JARVIS cfid 的 40 维 + V_atom、a、nat、M；目标：JARVIS λ；并给结构 λ 下的 ME Tc。"""
import json, os, statistics
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd060_structural_lambda.json")
pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging/材料库/jarvis_epc_data_figshare_1058.json")))}
me = {r["jid"]: r for r in json.load(open(os.path.join(
    os.path.dirname(ZERO), "Zero261117", "data", "eliashberg_full.json")))["rows"]}
M = {"H":1.008,"B":10.811,"C":12.011,"N":14.007,"O":15.999,"Al":26.982,"Si":28.085,
"S":32.06,"Sc":44.956,"Ti":47.867,"V":50.942,"Cr":52.0,"Mn":54.938,"Fe":55.845,
"Co":58.933,"Ni":58.693,"Cu":63.546,"Zn":65.38,"Ga":69.723,"Ge":72.63,"As":74.922,
"Se":78.971,"Zr":91.224,"Nb":92.906,"Mo":95.95,"Ru":101.07,"Rh":102.906,"Pd":106.42,
"Ag":107.868,"Cd":112.414,"In":114.818,"Sn":118.71,"Sb":121.76,"Te":127.6,"La":138.905,
"Hf":178.49,"Ta":180.948,"W":183.84,"Re":186.207,"Os":190.23,"Ir":192.217,"Pt":195.084,
"Au":196.967,"Hg":200.592,"Tl":204.38,"Pb":207.2,"Bi":208.98,"Mg":24.305,"Ca":40.078,
"Sr":87.62,"Ba":137.327,"Y":88.906,"Cs":132.905,"K":39.098,"Na":22.99,"Li":6.94,"Be":9.012}

recs = []
for p in pairs:
    j = jarvis.get(p["jid"]); m = me.get(p["jid"])
    if not j: continue
    at = j.get("atoms"); 
    if not isinstance(at, dict): continue
    els = at["elements"]; n = len(els)
    abc = at.get("abc") or [0,0,0]
    cfid = j.get("cfid") or []
    vat = at.get("volume_per_atom") or 0
    recs.append({"f": p["formula"], "jid": p["jid"], "lam": p["lam"], "wlog": p["wlog"],
                 "tc": p["Tc_exp"], "tc_me": m["Tc_full"] if m else None,
                 "cfid": cfid, "V": vat, "a": abc[0] if abc else 0, "nat": n,
                 "M": statistics.mean([M.get(e, 1) for e in els])})
print("n", len(recs), "cfid len", len(recs[0]["cfid"]) if recs else 0)

y = np.log([r["lam"] for r in recs])
feats = {}
for k in range(40):
    x = np.array([r["cfid"][k] if len(r["cfid"]) > k else np.nan for r in recs], float)
    mask = np.isfinite(x) & (x != 0)
    if mask.sum() > 20:
        feats[f"cfid[{k}]"] = round(float(np.corrcoef(x[mask], y[mask])[0, 1]), 3)
for key in ("V", "a", "nat", "M"):
    x = np.array([r[key] for r in recs], float)
    mask = np.isfinite(x) & (x > 0)
    if mask.sum() > 20:
        feats[key] = round(float(np.corrcoef(np.log(x[mask]), y[mask])[0, 1]), 3)
best = sorted(feats.items(), key=lambda kv: -abs(kv[1]))[:10]
out = {"meta": {"n": len(recs), "features": feats, "best": best},
       "note": "目标 log(JARVIS λ)；cfid 为 40 维 JARVIS 特征；V/a/nat/M 从结构取"}
json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
print(json.dumps({"n": len(recs), "best": best}, ensure_ascii=False, indent=1))
print("saved", OUT)
