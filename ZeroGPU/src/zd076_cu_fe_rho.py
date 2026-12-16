#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd076_cu_fe_rho.py — Cu/Fe 的 ρ(T)：Bloch-Grüneisen 声子通道 + 剩余电阻 +（Fe）自旋浴。
检验 293 K 的 5.8 倍与 T^5 → T 的过渡能否同时对上。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd076_cu_fe_rho.json")

def bg(T, A, Theta):
    if T <= 0: return 0.0
    x = np.linspace(1e-6, Theta/T, 600)
    integ = np.trapezoid(x**5/(np.expm1(x)*(1-np.exp(-x))), x)
    return A*(T/Theta)**5*integ

def rho_cu(T):
    Theta = 343.0; rho0 = 1.7e-9
    A = (1.68e-8 - rho0)/(bg(293, 1.0, Theta))
    return rho0 + bg(T, A, Theta), Theta, rho0, A

def rho_fe(T, spin_inf, Theta_s):
    Theta = 470.0; rho0 = 1.0e-8
    spin293 = spin_inf*(1.0 - np.exp(-(293.0/Theta_s)**2))
    A = (9.71e-8 - rho0 - spin293)/(bg(293, 1.0, Theta))
    spin = spin_inf*(1.0 - np.exp(-(T/Theta_s)**2))
    return rho0 + bg(T, A, Theta) + spin, Theta, rho0, A, spin

# 拟合 Fe 的自旋浴：293 K 时总电阻 9.71e-8
# 先取合理的自旋无序电阻上限 ~ 2.0e-7 左右，看拟合
for spin_inf in (6.0e-8, 8.0e-8, 1.0e-7):
    rho293, *_ = rho_fe(293, spin_inf, 300.0)
    print("spin_inf", spin_inf, "rho293", rho293)

T = np.array([4, 10, 20, 50, 77, 100, 150, 200, 250, 293, 400, 600])
cu = np.array([rho_cu(t)[0] for t in T])
fe = np.array([rho_fe(t, 8.0e-8, 350.0)[0] for t in T])
ratio = fe/cu
out = {"meta": {"formula": "rho(T)=rho0 + BG(T;A,Theta) + spin(T); BG=Bloch-Grueneisen",
                "Cu": {"Theta": 343, "rho0": 1.7e-9, "rho293": round(float(cu[9]),10)},
                "Fe": {"Theta": 470, "rho0": 1.0e-8, "spin_inf": 8.0e-8, "Theta_s": 350,
                       "rho293": round(float(fe[9]),10)},
                "ratio293": round(float(ratio[9]),3)},
       "table": [{"T": int(t), "rho_Cu": float(f"{c:.3e}"), "rho_Fe": float(f"{f:.3e}"),
                  "ratio": round(float(r),3)} for t,c,f,r in zip(T,cu,fe,ratio)]}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
