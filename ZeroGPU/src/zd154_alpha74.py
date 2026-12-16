#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd154_alpha74.py — 在 74 对上检验 λ=N(0)ε_F α²：逐条取 MP 能带底算 ε_F，
反解 α=sqrt(λ/(N(0)ε_F))。断点续跑。"""
import json, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT=os.path.join(ZERO,"ZeroGPU","results","zd154_alpha74.json")
KEY=open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
d143={r["formula"]:r for r in json.load(open(os.path.join(ZERO,"ZeroGPU","results","zd143_74_dos.json")))["rows"] if "mid" in r}
done={}
if os.path.exists(OUT):
    for r in json.load(open(OUT))["rows"]: done[r["formula"]]=r
rows=list(done.values())
rows.sort(key=lambda r:r["formula"])
with MPRester(KEY) as mpr:
    for f,src in d143.items():
        if any(r["formula"]==f for r in rows): continue
        rec={"formula":f,"lam":src["lam"],"N0_cell":src["N_EF"],"mid":str(src["mid"])}
        try:
            bs=mpr.get_bandstructure_by_material_id(str(src["mid"]))
            ef=float(bs.efermi); A=np.array(bs.bands[next(iter(bs.bands))],float)
            cross=((A-ef).min(axis=1)<0)&((A-ef).max(axis=1)>0)
            B=A[cross]; ebot=float(B.min()) if len(B) else float(A.min())
            epsF=ef-ebot
            rec.update({"epsF":round(epsF,3),"n_cross":int(cross.sum())})
        except Exception as ex:
            rec["err"]=f"{type(ex).__name__}"[:40]
        rows.append(rec)
        rows.sort(key=lambda r:r["formula"])
        json.dump({"rows":rows},open(OUT,"w"),ensure_ascii=False,indent=1)
        print(f, rec.get("epsF"), rec.get("err",""))
print("done")
