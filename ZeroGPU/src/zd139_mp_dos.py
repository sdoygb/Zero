#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd139_mp_dos.py — 从 Materials Project 拉真实 DOS，算 N(0)、γ、m*、A。
γ=π²/3 k_B²N(0)（每 mol）；m*=π²ħ²N(0)_vol/k_F；A=R_KW γ²（Kadowaki–Woods）。
"""
import json, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd139_mp_dos.json")
KEY = open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
MEV = 1.602176634e-19; hbar = 1.054571817e-34; me = 9.1093837015e-31
kB = 1.380649e-23; NA = 6.02214076e23
VAL = {"Al":3,"Cu":1,"Fe":2,"Nb":5,"V":5,"Mo":6,"Ta":5,"W":6,"Ni":2,"Pd":0,"Pt":0}
LIT_M = {"Al":1.0,"Cu":1.34,"Fe":2.4,"Nb":1.5,"V":2.0,"Mo":1.2,"Ta":1.4,"W":1.2,"Ni":2.2,"Pd":1.0,"Pt":1.0}
LIT_G = {"Al":1.35,"Cu":0.70,"Fe":4.9,"Nb":7.8,"V":9.3,"Mo":2.0,"Ta":5.9,"W":1.3,"Ni":7.0,"Pd":9.4,"Pt":6.5}
RKW = 1.0e-5

def n_ef(dos, ef):
    e = np.array(dos.energies, float); tot = 0.0
    for sp, arr in dos.densities.items():
        tot += float(np.interp(ef, e, np.array(arr, float)))
    return tot

rows = []
with MPRester(KEY) as mpr:
    for f, nv in VAL.items():
        cand = mpr.materials.summary.search(formula=f, fields=["material_id","is_metal","volume",
                "nsites","energy_above_hull"])
        cand = [d for d in cand if d.is_metal and d.volume and d.nsites]
        cand.sort(key=lambda d: (d.energy_above_hull if d.energy_above_hull is not None else 9, d.nsites))
        rec = {"f": f}
        for d in cand[:4]:
            try:
                dos = mpr.get_dos_by_material_id(d.material_id)
                ef = float(dos.efermi); V = float(d.volume); Z = int(d.nsites)
                Nc = n_ef(dos, ef)                   # states/eV/cell
                if Nc <= 0: continue
                N0_vol = Nc/MEV/(V*1e-30)            # states/(J m^3)
                gamma = np.pi**2/3*kB**2*Nc/MEV*(NA/Z)*1e3   # mJ/mol/K^2
                n = max(nv,1)/(V*1e-30)
                kF = (3*np.pi**2*n)**(1/3)
                mstar = np.pi**2*hbar**2*N0_vol/(kF*me)
                A = RKW*gamma**2
                rec.update({"mid": d.material_id, "ef": round(ef,3), "V_A3": round(V,2), "Z": Z,
                            "N_EF": round(Nc,4), "gamma": round(float(gamma),2),
                            "gamma_lit": LIT_G.get(f), "mstar": round(float(mstar),2),
                            "mstar_lit": LIT_M.get(f), "A_uOhm_cm": float(f"{A:.3e}")})
                break
            except Exception as e:
                continue
        if "mid" not in rec: rec["status"] = "no_dos"
        rows.append(rec)

out = {"meta": {"RKW": RKW, "note": "MP DOS → N(EF) → γ, m*, A", "n": len(rows)}, "rows": rows}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
