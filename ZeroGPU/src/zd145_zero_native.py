#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd145_zero_native.py — Zero 原生量：N(0) 由 Zb072 命题 11.2（同一个舞台谱，
半满 0.164055/t 每轨道每自旋），m* 由 Zb065 命题 3.11（m*=ħ²/(a²E'')）。
γ=π²/3 k_B² N(0)×2(自旋)×n_orb×(1+λ)。不拟合，只列 C 量（n_orb, t, a, λ）。"""
import json, os
import numpy as np
ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO,"ZeroGPU","results","zd145_zero_native.json")
MEV=1.602176634e-19; kB=1.380649e-23; NA=6.02214076e23; hbar=1.054571817e-34; me=9.1093837015e-31
N0_per_t = 0.164055     # Zb072 命题 11.2 核验值，每轨道每自旋
# 材料：n_orb（价轨道数），t（eV，由带宽 W/12 取），a（Å），λ（JARVIS 或文献）
mat = [
  ("Al", 4, 0.975, 4.05, 0.3928, 1.35, 1.0),
  ("Nb", 6, 0.417, 3.30, 0.7741, 7.8, 1.5),
  ("V",  6, 0.417, 3.02, 0.9587, 9.3, 2.0),
  ("Ta", 6, 0.500, 3.31, 0.7572, 5.9, 1.4),
]
rows=[]
for f, norb, t, a, lam, gexp, mlit in mat:
    N0 = 2*norb*N0_per_t/t          # 1/eV/atom（含自旋）
    gamma = np.pi**2/3*kB**2*(N0*NA/MEV)*1e3*(1+lam)   # mJ/mol/K^2
    mstar = hbar**2/(2*t*MEV*(a*1e-10)**2)/me
    rows.append({"f":f,"n_orb":norb,"t_eV":t,"a_A":a,"lam":lam,
                 "N0_per_eV_atom":round(float(N0),3),
                 "gamma_zero":round(float(gamma),2),"gamma_exp":gexp,
                 "ratio":round(float(gamma/gexp),2),
                 "mstar_zero":round(float(mstar),2),"mstar_lit":mlit})
out={"meta":{"N0_per_t":N0_per_t,"note":"Zb072 命题 11.2 + Zb065 命题 3.11；n_orb,t,a,λ 为 C"},
     "rows":rows}
json.dump(out,open(OUT,"w"),ensure_ascii=False,indent=1)
print(json.dumps(out,ensure_ascii=False,indent=1))
