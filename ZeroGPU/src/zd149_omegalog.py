#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd149_omegalog.py — ω_log 的 Zero 公式：Debye 型浴谱（Zb072 命题 9.6）的 log 矩
ω_log = e^{-1/3}·ω_max = 2.482 c/a，c=sqrt(K/ρ) 取 MP 的 bulk modulus 与 density。"""
import json, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT=os.path.join(ZERO,"ZeroGPU","results","zd149_omegalog.json")
KEY=open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
hbar=1.054571817e-34; kB=1.380649e-23
# 与 JARVIS 对表用的 ω_log（K），来自实验Tc_匹配
pairs={p['formula']:p for p in json.load(open(os.path.join(ZERO,'_staging/实验Tc_匹配.json')))['pairs']}
mat=[("Al","Al1"),("Nb","Nb1"),("V","V1"),("Ta","Ta1"),("Cu",None),("Fe",None),("Ni",None),("Mo",None),("W",None),("Pd",None),("Pt",None)]
rows=[]
with MPRester(KEY) as mpr:
    for el,pf in mat:
        rec={"f":el}
        try:
            docs=mpr.materials.summary.search(formula=el, fields=["material_id","volume","nsites","bulk_modulus","density","is_metal","energy_above_hull"])
            docs=[d for d in docs if d.is_metal and d.density and d.bulk_modulus]
            docs.sort(key=lambda d:(d.energy_above_hull if d.energy_above_hull is not None else 9, d.nsites))
            d=docs[0]
            bm=d.bulk_modulus
            K=(bm.get('voigt') if isinstance(bm,dict) else getattr(bm,'voigt',None))
            rho=d.density
            a=(d.volume/d.nsites)**(1/3)  # Å（每原子体积的立方根）
            if K is None: raise ValueError('no K')
            c=np.sqrt(K*1e9/(rho*1000))   # m/s；K 是 GPa，density 是 g/cm^3
            wl=2.482*c/(a*1e-10); T=hbar*wl/kB
            rec.update({"mid":d.material_id,"K_GPa":round(float(K),1),"rho":round(float(rho),2),
                        "a_A":round(float(a),2),"c_km_s":round(float(c/1e3),2),"wlog_K":round(float(T),1)})
            if pf and pf in pairs: rec["wlog_jarvis"]=round(pairs[pf]["wlog"],1)
        except Exception as ex:
            rec["err"]=str(ex)[:60]
        rows.append(rec)
        print(rec)
json.dump({"rows":rows},open(OUT,"w"),ensure_ascii=False,indent=1)
k=[r for r in rows if 'wlog_jarvis' in r]
if k:
    rat=[r['wlog_K']/r['wlog_jarvis'] for r in k]
    print('与 JARVIS 比值:', [round(x,2) for x in rat], '中位', round(float(np.median(rat)),3))
