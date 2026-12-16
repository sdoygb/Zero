#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd159_alphaD.py — 把 λ 的对象改正：完整式 λ=N(0)(D k_F)^2/(Mω^2)，D=α_D t。
反解 α_D=D/t 并与 Zc035 §5.7 的 βR_0=R_0√(Φ/D_b) 比。"""
import json, os
import numpy as np
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT=os.path.join(ZERO,"ZeroGPU","results","zd159_alphaD.json")
hbar=1.054571817e-34; kB=1.380649e-23; mp_=1.67262192369e-27
ATOMM={"Al":27,"Nb":92.9,"V":50.9,"Ta":180.9,"Cu":63.5,"Fe":55.8,"Ni":58.7,"Mo":95.9,"W":183.8,"Pd":106.4,"Pt":195.1}
# f, nv, V_atom(A^3), R0(nn,A), N0(states/eV/atom), epsF(eV), Ecoh(eV/atom), z_nn, wlog(K), lam
mat=[("Al",3,16.6,2.86,0.388,10.18,3.39,12,298.1,0.393),("Nb",5,17.9,2.86,1.695,4.00,7.57,8,221.6,0.774),
     ("V",5,13.9,2.62,1.992,3.40,5.31,8,260.2,0.959),("Ta",5,18.0,2.86,1.440,4.39,8.10,8,165.0,0.757),
     ("Cu",1,11.8,2.56,0.310,2.90,3.49,12,343.0,0.13),("Fe",2,11.7,2.48,1.058,1.89,4.28,8,470.0,0.20),
     ("Ni",2,10.9,2.49,1.938,1.43,4.44,12,450.0,0.30),("Mo",6,15.6,2.73,0.591,3.22,6.82,8,450.0,0.42),
     ("W",6,15.9,2.74,0.391,3.47,8.90,8,400.0,0.28),("Pd",0.6,14.7,2.75,2.374,2.84,3.89,12,274.0,0.30),
     ("Pt",0.6,15.1,2.77,2.260,3.55,5.84,12,240.0,0.40)]
rows=[]
for f,nv,Va,R0,N0,ef,Ec,zn,wl,lam in mat:
    V=Va*1e-30; n=nv/V; kF=(3*np.pi**2*n)**(1/3); a=(Va*1e-30)**(1/3)
    kappa=kF*a; t=ef/kappa**2; tk=t*kF*1e-10
    M=ATOMM[f]*mp_; w=wl*kB/hbar; Phi=M*w*w
    Phi_eVA2=Phi*6.241509e-2
    alphaD=np.sqrt(lam*Phi_eVA2/(N0*tk**2))
    Db=2*Ec/zn; betaR=R0*np.sqrt(Phi_eVA2/Db)
    rows.append({"f":f,"t_eV":round(float(t),3),"t_kF":round(float(tk),3),"Phi_eVA2":round(float(Phi_eVA2),2),
                 "alphaD":round(float(alphaD),2),"betaR0_pred":round(float(betaR),2),"ratio":round(float(alphaD/betaR),2)})
ad=np.array([r['alphaD'] for r in rows]); bp=np.array([r['betaR0_pred'] for r in rows])
out={"meta":{"alphaD_median":round(float(np.median(ad)),2),"betaR0_median":round(float(np.median(bp)),2),
             "ratio_median":round(float(np.median(ad/bp)),2)},
     "rows":rows}
json.dump(out,open(OUT,"w"),ensure_ascii=False,indent=1)
print(json.dumps(out,ensure_ascii=False,indent=1))
