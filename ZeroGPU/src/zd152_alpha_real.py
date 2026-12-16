#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd152_alpha_real.py — 用 MP 能带的真实带底（E_F - E_bot）重算 α=D/t=sqrt(λ/(N(0)ε_F))。"""
import json, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT=os.path.join(ZERO,"ZeroGPU","results","zd152_alpha_real.json")
KEY=open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
# λ 实测（Al/Nb/V/Ta 来自 JARVIS 对表；其余文献）
LAM={"Al":0.393,"Nb":0.774,"V":0.959,"Ta":0.757,"Cu":0.13,"Fe":0.20,"Ni":0.30,"Mo":0.42,"W":0.28,"Pd":0.30,"Pt":0.40}
N0={"Al":0.388,"Nb":1.695,"V":1.992,"Ta":1.440,"Cu":0.310,"Fe":1.058,"Ni":1.938,"Mo":0.591,"W":0.391,"Pd":2.374,"Pt":2.260}
MID={"Al":"mp-134","Nb":"mp-75","V":"mp-146","Ta":"mp-50","Cu":"mp-30","Fe":"mp-13","Ni":"mp-23","Mo":"mp-129","W":"mp-91","Pd":"mp-2","Pt":"mp-126"}
rows=[]
with MPRester(KEY) as mpr:
    for f,mid in MID.items():
        rec={"f":f,"mid":mid}
        try:
            bs=mpr.get_bandstructure_by_material_id(mid)
            ef=float(bs.efermi); A=np.array(bs.bands[next(iter(bs.bands))],float)
            ebot=float(A.min()); efu=ef-ebot
            a=np.sqrt(LAM[f]/(N0[f]*efu))
            rec.update({"ef":round(ef,2),"ebot":round(ebot,2),"epsF":round(efu,2),"alpha":round(float(a),3)})
        except Exception as ex:
            rec["err"]=f"{type(ex).__name__}: {ex}"[:60]
        rows.append(rec); print(rec)
ok=[r for r in rows if 'alpha' in r]
al=np.array([r['alpha'] for r in ok])
print('alpha 中位 %.3f 范围 [%.3f, %.3f]'%(np.median(al),al.min(),al.max()))
json.dump({"rows":rows,"median":float(np.median(al))},open(OUT,"w"),ensure_ascii=False,indent=1)
