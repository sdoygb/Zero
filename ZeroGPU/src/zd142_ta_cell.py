#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd142_ta_cell.py — ③ 换小的 Ta 相重取 DOS（修 mp-569794 大胞元问题）。"""
import json, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester
ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd142_ta_cell.json")
KEY = open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
MEV=1.602176634e-19; kB=1.380649e-23; NA=6.02214076e23
with MPRester(KEY) as mpr:
    docs = mpr.materials.summary.search(formula="Ta", fields=["material_id","is_metal","volume","nsites","energy_above_hull","symmetry"])
    cand = sorted([d for d in docs if d.is_metal and d.volume and d.nsites], key=lambda d: (d.nsites, d.energy_above_hull if d.energy_above_hull is not None else 9))
    rows=[]
    for d in cand[:8]:
        rec={"mid":d.material_id,"nsites":d.nsites,"V":round(float(d.volume),2),"e_above":round(float(d.energy_above_hull),4) if d.energy_above_hull is not None else None}
        try:
            dos = mpr.get_dos_by_material_id(d.material_id)
            e=np.array(dos.energies,float); ef=float(dos.efermi)
            Nc=sum(float(np.interp(ef,e,np.array(arr,float))) for arr in dos.densities.values())
            g=np.pi**2/3*kB**2*Nc/MEV*(NA/int(d.nsites))*1e3
            rec.update({"ef":round(ef,3),"N_EF":round(Nc,4),"gamma":round(float(g),2)})
        except Exception as ex:
            rec["err"]=type(ex).__name__
        rows.append(rec)
out={"rows":rows,"lit_gamma":5.9}
json.dump(out,open(OUT,"w"),ensure_ascii=False,indent=1)
print(json.dumps(out,ensure_ascii=False,indent=1))
