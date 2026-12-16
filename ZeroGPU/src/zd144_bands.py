#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd144_bands.py — ② 从 MP 拉 band_structure：数 E_F 处穿越的带数 z，
并用 m*_band = m*_app / z^{2/3} 修 d 金属的高估。"""
import json, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester
ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd144_bands.json")
KEY = open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
mp139 = {r["f"]: r for r in json.load(open(os.path.join(ZERO,"ZeroGPU","results","zd139_mp_dos.json")))["rows"] if "mid" in r}
with MPRester(KEY) as mpr:
    rows=[]
    for f, r in mp139.items():
        rec={"f":f,"mid":r["mid"],"mstar_app":r["mstar"]}
        try:
            bs = mpr.get_bandstructure_by_material_id(r["mid"])
            ef = float(bs.efermi)
            bands = bs.bands
            # bands: dict spin -> ndarray (nbands, nk)
            z = 0; allbands=[]
            for sp, arr in bands.items():
                arr = np.array(arr, float)
                allbands.append(arr)
            A = np.vstack(allbands) if len(allbands)>1 else allbands[0]
            # 每条带的 (E-EF) 在路径上的 min/max
            z = int(np.sum((A - ef).min(axis=1) < 0)) if A.ndim==2 else 0
            # 更严格：穿越 = min<0<max
            zc = int(np.sum(((A - ef).min(axis=1) < 0) & ((A - ef).max(axis=1) > 0)))
            rec.update({"ef":round(ef,3),"nbands":int(A.shape[0]) if A.ndim==2 else None,
                        "z_cross": zc, "mstar_band": round(float(r["mstar"]/(max(zc,1)**(2/3))),2)})
        except Exception as ex:
            rec["err"]=f"{type(ex).__name__}: {ex}"[:80]
        rows.append(rec)
        print(f, rec.get("z_cross"), rec.get("mstar_band"), rec.get("err",""))
json.dump({"rows":rows},open(OUT,"w"),ensure_ascii=False,indent=1)
print("done")
