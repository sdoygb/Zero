#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd147_ee_A.py — ① 把 e-e 浴接进 Zb072 的 Γ：S_eh(ω)∝ω、n_B≈T/ω ⇒ Γ∝T²。
数值估 Fermi 液体的 A 与 Al 的实测 A 比。"""
import json, os
import numpy as np
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT=os.path.join(ZERO,"ZeroGPU","results","zd147_ee_A.json")
hbar=1.054571817e-34; me=9.1093837015e-31; e=1.602176634e-19; kB=1.380649e-23
# Al
n=1.81e29; a=4.05e-10; aB=5.29177e-11
kF=(3*np.pi**2*n)**(1/3); EF=hbar**2*kF**2/(2*me)
# Thomas-Fermi 屏�蔽：κ²=4πe²N(0)，N(0)=m kF/(π²ħ²)（命题 11.8 的恒等式 N(0)V_C(0)=1）
N0=me*kF/(np.pi**2*hbar**2)
kappa2=4*np.pi*e*e*N0
def rate(T):
    # 标准 FL 准粒子散射率量级：1/τ = (π/8)(k_BT)²/(ħ E_F) × ln(1+ (2kF/κ)²)
    x=1+(2*kF/np.sqrt(kappa2))**2
    return (np.pi/8)*(kB*T)**2/(hbar*EF)*np.log(x)
T=300.0
inv_tau=rate(T); tau=1/inv_tau
rho=me/(n*e*e*tau)
A_bare=rho/T**2
# 用 Al 的 ρ(300) 反推的 A（zd091）
A_meas=2.88e-13
# 声子项的粗略量级（Bloch-Grüneisen 高温极限 ρ∝T）
out={"meta":{"n":n,"kF":float(f"{kF:.3e}"),"EF_eV":round(EF/e,2),
             "kappa_inv_A":round(float(1/np.sqrt(kappa2)/1e-10),2),
             "N0_Vc":round(float(N0*4*np.pi*e*e/kappa2),6),
             "T":T},
     "inv_tau":float(f"{inv_tau:.3e}"),"tau":float(f"{tau:.3e}"),
     "rho_ee":float(f"{rho:.3e}"),"A_bare":float(f"{A_bare:.3e}"),
     "A_meas":A_meas,"ratio_meas_over_bare":float(f"{A_meas/A_bare:.3e}")}
json.dump(out,open(OUT,"w"),ensure_ascii=False,indent=1)
print(json.dumps(out,ensure_ascii=False,indent=1))
