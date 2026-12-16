#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd143_74_dos.py — ① 对 74 对材料：JARVIS 结构 → MP 匹配 → DOS → γ_band，
再 γ=γ_band(1+λ)、A=R_KW γ²。逐条落盘，可断点续跑。"""
import json, os, warnings, re
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester
from pymatgen.core import Composition

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd143_74_dos.json")
KEY = open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
MEV=1.602176634e-19; kB=1.380649e-23; NA=6.02214076e23
RKW=1e-5
pairs = json.load(open(os.path.join(ZERO,"_staging/实验Tc_匹配.json")))["pairs"]
jarvis = {r["jid"]: r for r in json.load(open(os.path.join(ZERO,"_staging","材料库","jarvis_epc_data_figshare_1058.json")))}
done = {}
if os.path.exists(OUT):
    for r in json.load(open(OUT)).get("rows",[]): done[r["formula"]]=r
rows = list(done.values())
with MPRester(KEY) as mpr:
    for p in pairs:
        f = p["formula"]
        if f in done: continue
        rec = {"formula": f, "lam": p["lam"], "wlog": round(p["wlog"],1), "tc": round(p["Tc_exp"],2)}
        try:
            j = jarvis.get(p["jid"])
            if not j: raise ValueError("no jarvis")
            at = j["atoms"]; lat = np.array(at["lattice_mat"], float); n = len(at["elements"])
            V = abs(np.linalg.det(lat)); vpa = V/n
            comp = Composition("".join(at["elements"])).reduced_formula
            docs = mpr.materials.summary.search(formula=comp, fields=["material_id","volume","nsites","is_metal","energy_above_hull"])
            if not docs: raise ValueError("no mp")
            docs = [d for d in docs if d.is_metal and d.volume and d.nsites]
            if not docs: raise ValueError("no metal")
            docs.sort(key=lambda d: abs(d.volume/d.nsites - vpa))
            d = docs[0]
            dos = mpr.get_dos_by_material_id(d.material_id)
            e = np.array(dos.energies,float); ef=float(dos.efermi)
            Nc = sum(float(np.interp(ef,e,np.array(a,float))) for a in dos.densities.values())
            gb = np.pi**2/3*kB**2*Nc/MEV*(NA/int(d.nsites))*1e3
            gp = gb*(1+p["lam"]); Ap = RKW*gp**2
            rec.update({"mid": d.material_id, "vpa_mp": round(float(d.volume/d.nsites),2),
                        "vpa_jarvis": round(float(vpa),2), "N_EF": round(Nc,4),
                        "gamma_band": round(float(gb),2), "gamma_pred": round(float(gp),2),
                        "A_pred": float(f"{Ap:.3e}")})
        except Exception as ex:
            rec["err"] = f"{type(ex).__name__}: {ex}"[:80]
        rows.append(rec)
        json.dump({"rows": rows}, open(OUT,"w"), ensure_ascii=False, indent=1)
        print(f, rec.get("gamma_pred"), rec.get("err",""))
out = {"meta": {"n": len(rows), "ok": sum(1 for r in rows if "gamma_pred" in r)}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print("done", len(rows))
