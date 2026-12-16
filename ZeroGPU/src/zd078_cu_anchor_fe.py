#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd078_cu_anchor_fe.py — 以 Cu 的 ρ(293) 为锚，用 Zero 的 ρ=mΓ/(ne²) 与
六因素 η 算 Fe 的电阻：Γ_Fe/Γ_Cu 由声子（Θ_D、g）+ 自旋（η_Fe）给。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd078_cu_anchor_fe.json")
E = 1.602176634e-19; M = 9.1093837015e-31
# 铜锚
RHO_CU = 1.68e-8; N_CU = 8.5e28; TH_CU = 343.0
GAMMA_CU = RHO_CU*N_CU*E*E/M
# 铁
N_FE = 1.7e29; TH_FE = 470.0
# 声子通道：Gamma_ph ∝ A(T/Theta)^5∫...；比值用同温度下的 BG 归一化
def bg(T, Theta):
    if T <= 0: return 0.0
    x = np.linspace(1e-6, Theta/T, 600)
    return (T/Theta)**5*np.trapezoid(x**5/(np.expm1(x)*(1-np.exp(-x))), x)
# Fe 的自旋交换：取 d 带有效交换 ~0.1 eV（放大到 meV 级是 Fe 的自旋涨落）
J_FE = 0.1   # eV
def eta_spin(T, J):
    return np.tanh(J/(2*T*8.617333262e-5))
# Fe 的声子耦合 g_Fe/g_Cu：Zc035 D/t 标度，d 带 D/t 约为 s 带的 2 倍
g_ratio = 2.0
T = 293.0
gam_ph_cu = bg(T, TH_CU); gam_ph_fe = bg(T, TH_FE)
eta = eta_spin(T, J_FE)
# 声子通道按 g^2 缩放，自旋通道按 η 加权（取与声子同量级的上限）
gam_fe_ph = GAMMA_CU*(gam_ph_fe/gam_ph_cu)*g_ratio**2
gam_fe_spin = GAMMA_CU*eta*g_ratio
gam_fe = gam_fe_ph + gam_fe_spin
rho_fe = gam_fe*M/(N_FE*E*E)
out = {"meta": {"rho_Cu": RHO_CU, "Gamma_Cu": float(f"{GAMMA_CU:.3e}"),
                "n_Cu": N_CU, "n_Fe": N_FE, "Theta_Cu": TH_CU, "Theta_Fe": TH_FE,
                "g_ratio": g_ratio, "J_Fe_eV": J_FE, "eta_Fe": round(float(eta),3),
                "Gamma_ph_ratio": round(float(gam_ph_fe/gam_ph_cu),3),
                "Gamma_Fe": float(f"{gam_fe:.3e}"),
                "rho_Fe": float(f"{rho_fe:.3e}"),
                "rho_ratio": round(float(rho_fe/RHO_CU),3),
                "measured_ratio": 5.78}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
