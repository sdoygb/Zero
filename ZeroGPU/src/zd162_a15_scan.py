#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd162_a15_scan.py — A15（Pm-3n）家族扫描：MP 的 8 位胞二元金属相，
取 N(0)（states/eV/atom），与 74 对里已知 A15 的 Tc 对照，给候选排序。"""
import json, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT=os.path.join(ZERO,"ZeroGPU","results","zd162_a15_scan.json")
KEY=open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
MEV=1.602176634e-19; kB=1.380649e-23; NA=6.02214076e23
with MPRester(KEY) as mpr:
    docs=mpr.materials.summary.search(spacegroup_number=223, nelements=2, is_metal=True,
        fields=["material_id","formula_pretty","nsites","volume","energy_above_hull","bulk_modulus","density"])
    docs=[d for d in docs if d.nsites<=8 and d.energy_above_hull is not None and d.energy_above_hull<0.15]
    rows=[]
    for d in docs:
        rec={"mid":str(d.material_id),"f":d.formula_pretty,"ehull":round(float(d.energy_above_hull),3),"n":d.nsites}
        try:
            dos=mpr.get_dos_by_material_id(str(d.material_id))
            e=np.array(dos.energies,float); ef=float(dos.efermi)
            Nc=sum(float(np.interp(ef,e,np.array(a,float))) for a in dos.densities.values())
            rec["N0"]=round(Nc/int(d.nsites),3)
            N0v=Nc/MEV/(d.volume*1e-30)
            rec["omega_proxy"]=None
            bm=d.bulk_modulus
            if bm:
                K=(bm.get('voigt') if isinstance(bm,dict) else getattr(bm,'voigt',None))
                if K:
                    c=np.sqrt(K*1e9/(d.density*1000)); a=(d.volume/d.nsites)**(1/3)
                    wl=2.482*c/(a*1e-10); rec["omega_proxy"]=round(float(1.0546e-34*wl/1.380649e-23),0)
        except Exception as ex:
            rec["err"]=type(ex).__name__
        rows.append(rec)
    rows.sort(key=lambda r:-r.get("N0",0))
    json.dump({"rows":rows},open(OUT,"w"),ensure_ascii=False,indent=1)
    print("n=",len(rows))
    for r in rows[:20]:
        print("%-10s %-8s N0=%5.2f omega=%s"%(r['f'],r['mid'],r.get('N0',0),r.get('omega_proxy')))
