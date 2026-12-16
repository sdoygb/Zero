#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd164_light_pool.py — 轻元素（B/C/N/H）金属相的 ω_log 代理池：
ω_log=2.482√(K/ρ)/a，K 取 MP 的 bulk modulus voigt、ρ 密度、a=(V/原子)^{1/3}。"""
import json, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT=os.path.join(ZERO,"ZeroGPU","results","zd164_light_pool.json")
KEY=open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
hbar=1.054571817e-34; kB=1.380649e-23
seen={}
with MPRester(KEY) as mpr:
    for el in ["B","C","N","H"]:
        try:
            docs=mpr.materials.summary.search(elements=[el], is_metal=True,
                fields=["material_id","formula_pretty","volume","nsites","bulk_modulus","density",
                        "energy_above_hull","is_stable"], chunk_size=1000, num_chunks=40)
        except Exception as ex:
            print(el,"ERR",type(ex).__name__,ex); continue
        print(el,"docs",len(docs))
        for d in docs:
            mid=str(d.material_id)
            if mid in seen: continue
            bm=d.bulk_modulus
            K=(bm.get('voigt') if isinstance(bm,dict) else getattr(bm,'voigt',None)) if bm else None
            if not (K and d.density and d.volume and d.nsites): continue
            a=(d.volume/d.nsites)**(1/3)
            c=np.sqrt(K*1e9/(d.density*1000))
            w=2.482*c/(a*1e-10); T=hbar*w/kB
            seen[mid]={"mid":mid,"f":d.formula_pretty,"n":d.nsites,"K":round(float(K),1),
                       "rho":round(float(d.density),2),"a":round(float(a),2),
                       "c_kms":round(float(c/1e3),2),"wlog_K":round(float(T),0),
                       "ehull":round(float(d.energy_above_hull),3) if d.energy_above_hull is not None else None,
                       "stable":bool(d.is_stable)}
    rows=list(seen.values())
    rows.sort(key=lambda r:-r['wlog_K'])
    json.dump({"meta":{"n":len(rows)},"rows":rows},open(OUT,"w"),ensure_ascii=False,indent=1)
    print("total",len(rows))
    for r in rows[:25]:
        print("%-14s %-10s w=%5.0f c=%5.2f K=%6.1f eh=%s"%(r['f'],r['mid'],r['wlog_K'],r['c_kms'],r['K'],r['ehull']))
