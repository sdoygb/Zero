#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd137_mstar.py — ③+⑥ 的传统路线：
(i) 用 Hückel 紧束缚谱算 N(0)（展宽的态密度），再算 m*/m_e = π²ħ²N(0)/k_F/m_e；
(ii) γ = π²k_B²N(0)V_m/3；
(iii) A = R_KW γ²（Kadowaki–Woods）作 T² 系数的传统估计。
"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd137_mstar.json")
RAD = {"Al":1.21,"Cu":1.32,"Fe":1.32,"Nb":1.64,"Pb":1.46,"Sn":1.39,"V":1.53,"Ti":1.60,
"Mo":1.54,"Ta":1.70,"W":1.62,"Ni":1.24,"Co":1.26,"Cr":1.39,"Mn":1.39,"Pd":1.39,"Pt":1.36}
VAL = {"Al":3,"Cu":1,"Fe":2,"Nb":5,"Pb":4,"Sn":4,"V":5,"Ti":4,"Mo":6,"Ta":5,"W":6,
"Ni":2,"Co":3,"Cr":1,"Mn":2,"Pd":0,"Pt":0}
MEV = 1.602176634e-19
hbar = 1.054571817e-34; me = 9.1093837015e-31; kB = 1.380649e-23
Na = 6.02214076e23
lit_mstar = {"Al":1.0,"Cu":1.34,"Fe":2.4,"Nb":1.5,"Pb":1.5,"Sn":1.0,"V":2.0,"Ti":2.5,
             "Mo":1.2,"Ta":1.4,"W":1.2,"Ni":2.2,"Co":2.0,"Cr":1.0,"Mn":1.0,"Pd":1.0,"Pt":1.0}

def huckel_dos(L, sigma=0.2):
    # 3D 立方 Hückel：ε(k) = -2t(cos kx a + cos ky a + cos kz a)
    ks = np.linspace(-np.pi, np.pi, L, endpoint=False)
    kx, ky, kz = np.meshgrid(ks, ks, ks, indexing="ij")
    eps = -(np.cos(kx)+np.cos(ky)+np.cos(kz))  # t=1（单位 t）
    e = eps.ravel()
    # 半满 E_F = 0；DOS 展宽（单位 1/t）
    w = np.exp(-e**2/(2*sigma**2))/(sigma*np.sqrt(2*np.pi))
    return float(w.mean())

def analyze(name, a_ang, n_val):
    a = a_ang*1e-10
    dos_per_atom = huckel_dos(24)  # per orbital per t
    # 换算：N(0)_vol = dos_per_atom / (a^3) per (unit of t)
    # 取 t=1 eV 作标尺：N(0)[1/eV/m^3] = dos_per_atom / a^3 / 1.0 eV
    N0_vol = dos_per_atom/a**3/MEV   # 1/(J m^3)
    n = n_val/a**3                  # electrons per m^3
    kF = (3*np.pi**2*n)**(1/3)
    mstar = np.pi**2*hbar**2*N0_vol/(kF*me)
    Vm = a**3*Na/4.0                # 简化：每元胞 4 原子
    gamma = np.pi**2*kB**2*N0_vol*Vm/3*1e3  # mJ/mol K^2
    RKW = 1.0e-5
    A = RKW*gamma**2
    return {"f": name, "a_Ang": a_ang, "n_per_m3": float(f"{n:.3e}"),
            "N0_eV": float(f"{N0_vol*MEV:.3e}"), "mstar_calc": round(float(mstar),3),
            "mstar_lit": lit_mstar.get(name), "gamma_mJ": round(float(gamma),2),
            "A_uOhm_cm": float(f"{A:.3e}")}

rows=[]
for name,a_ang,nv in (("Al",4.05,3),("Cu",3.61,1),("Fe",2.87,2),("Nb",3.30,5),
                      ("V",3.02,5),("Mo",3.15,6),("Ta",3.31,5),("W",3.16,6)):
    rows.append(analyze(name,a_ang,nv))
out={"meta":{"note":"Hückel(t=1eV)+DOS 展宽；m*=π²ħ²N(0)/k_F；γ=π²k_B²N(0)V_m/3；A=R_KW γ²,R_KW=1e-5"},
     "rows":rows}
json.dump(out,open(OUT,"w"),ensure_ascii=False,indent=1)
print(json.dumps(out,ensure_ascii=False,indent=1))
print("saved",OUT)
