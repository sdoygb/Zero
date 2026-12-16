#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd138_mstar_cal.py — ③：用带宽标定 t（W≈12t），重算 m*；
并给出 Zero 侧的标度 m*/m_e ∝ ħ²/(t a²) / m_e。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd138_mstar_cal.json")
MEV = 1.602176634e-19; hbar = 1.054571817e-34; me = 9.1093837015e-31

def huckel_dos(sigma=0.2, L=24):
    ks = np.linspace(-np.pi, np.pi, L, endpoint=False)
    kx, ky, kz = np.meshgrid(ks, ks, ks, indexing="ij")
    e = -(np.cos(kx)+np.cos(ky)+np.cos(kz)).ravel()
    return float(np.exp(-e**2/(2*sigma**2)).mean()/(sigma*np.sqrt(2*np.pi)))

dos_atom = huckel_dos()  # per orbital per t
mat = [("Al",4.05,3,11.7),("Cu",3.61,1,4.0),("Fe",2.87,2,4.5),("Nb",3.30,5,5.0),
       ("V",3.02,5,5.0),("Mo",3.15,6,5.5),("Ta",3.31,5,6.0),("W",3.16,6,6.5),
       ("Ni",3.52,2,3.5),("Pd",3.89,0,5.0),("Pt",3.92,0,6.0)]
lit = {"Al":1.0,"Cu":1.34,"Fe":2.4,"Nb":1.5,"V":2.0,"Mo":1.2,"Ta":1.4,"W":1.2,"Ni":2.2,"Pd":1.0,"Pt":1.0}
rows=[]
for name,a_ang,nv,W in mat:
    a=a_ang*1e-10; t=W/12.0
    N0 = dos_atom/a**3/(t*MEV)   # 1/(J m^3)
    n = max(nv,1)/a**3
    kF=(3*np.pi**2*n)**(1/3)
    ms=np.pi**2*hbar**2*N0/(kF*me)
    rows.append({"f":name,"a":a_ang,"W_eV":W,"t_eV":round(t,3),
                 "mstar":round(float(ms),2),"lit":lit.get(name),
                 "ratio":round(float(ms/lit[name]),2) if lit.get(name) else None})
rat=[r["ratio"] for r in rows if r["ratio"]]
out={"meta":{"n":len(rows),"dos_per_t":round(dos_atom,4),
             "ratio_median":round(float(np.median(rat)),2),
             "note":"t=W/12；m*=π²ħ²N(0)/k_F；Zero 侧标度 m*∝ħ²/(t a²)"},"rows":rows}
json.dump(out,open(OUT,"w"),ensure_ascii=False,indent=1)
print(json.dumps(out,ensure_ascii=False,indent=1))
print("saved",OUT)
