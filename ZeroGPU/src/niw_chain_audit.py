#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""niw_chain_audit.py — Ni-W/C 全链复盘：逐项重算 + 两处岔路 + 几何判据。

只做重算与量级核对；所有外部输入标注来源。
输出 results/niw_chain_audit.json。
"""
import json, math, os
HERE=os.path.dirname(os.path.abspath(__file__)); ZERO=os.path.dirname(os.path.dirname(HERE))
OUT=os.path.join(ZERO,"ZeroGPU","results","niw_chain_audit.json")
A_B=0.529177
HBAR=1.054571817e-34; KB=1.380649e-23; EV=1.602176634e-19

# --- 1. C–Ni80W20 键：electroplate_tc.py 的公式独立重算
Z_M,N_STAR=4.8,3.4                     # Slater（脚本 C）
kappa_M=Z_M/(N_STAR*A_B)               # 2.669 1/A
kappa_C=3.07; R_COV=1.26; R=R_COV+0.77 # 2.03 A
kappa=0.5*(kappa_C+kappa_M)
n_I=kappa*R-1
t0_M,R0_M=0.95,2.54
t_C=2.5*(1.54/R)**(kappa_C*1.54-1)
t_M=t0_M*(R0_M/R)**(kappa_M*R0_M-1)
t_I=math.sqrt(t_C*t_M)
D_I=n_I*t_I
print("D_I 链: R=%.3f kappa=%.3f n_I=%.3f t_C=%.3f t_M=%.3f t_I=%.3f D_I=%.3f"%(R,kappa,n_I,t_C,t_M,t_I,D_I))

# --- 2. 两处岔路
K_CORR=8.18e-3   # Zd031 每原胞
K_OLD=0.166      # 超胞总和（旧）
N_B=1.561
print("lambda1(K_corr)=%.3f  lambda1(K_old)=%.2f"%(K_CORR*N_B*D_I**2, K_OLD*N_B*D_I**2))

# --- 3. 界面模：两种约化质量
mu_eff=3.86      # Zd029 的价加权（I）
mu_phys=10.0     # C–Ni/W 的约化质量（~10 amu）
K_I=320.0        # Morse：2a^2 D，a=2.0 1/A，D=2.5 eV -> 320 N/m
def omega_K(K,mu): return (math.sqrt(K/(mu*1.66054e-27))/2/math.pi)/ (KB/ (2*math.pi*HBAR)) if False else HBAR*math.sqrt(K/(mu*1.66054e-27))/KB
w_eff=omega_K(K_I,mu_eff); w_phys=omega_K(K_I,mu_phys)
print("omega_I: mu_eff=3.86 -> %.0f K ; mu_phys=10.0 -> %.0f K"%(w_eff,w_phys))

# --- 4. M_eff / T_c（McMillan, mu*=0.12）
MU=0.12
def tc(lam,w):
    den=lam-MU*(1+0.62*lam)
    if den<=0: return 0.0
    return (w/1.2)*math.exp(-1.04*(1+lam)/den)
lam1=K_CORR*N_B*D_I**2
for w in (w_eff,w_phys):
    req=None
    lo,hi=MU/(1-0.62*MU)+1e-9,50
    for _ in range(200):
        mid=(lo+hi)/2
        if tc(mid,w)<195: lo=mid
        else: hi=mid
    req=(lo+hi)/2
    print("w=%.0f: lambda_req(195K)=%.2f M_req=%.1f ; Tc(M=1,2,4,6)=%.0f,%.0f,%.0f,%.0f"%(
        w,req,req/lam1,tc(lam1,w),tc(2*lam1,w),tc(4*lam1,w),tc(6*lam1,w)))

# --- 5. 几何：195 K 的 2xi 与 f
def xi_nm(vf,tcK): return HBAR*vf/(math.pi*1.76*KB*tcK)*1e9
for vf in (4.6e5,1.33e6):
    x=xi_nm(vf,195)
    print("vF=%.2e: xi(195K)=%.1f nm, 2xi=%.1f nm"%(vf,x,2*x))
f={}
for d in (10,20,50):
    f[str(d)]=[min(1,2*xi_nm(vf,195)/d) for vf in (4.6e5,1.33e6)]
print("f=2xi/d (195 K):",f)

payload={"D_I":{"R":R,"kappa":kappa,"n_I":n_I,"t_C":t_C,"t_M":t_M,"t_I":t_I,"D_I":D_I},
 "K":{"corr":K_CORR,"old":K_OLD,"lam1_corr":lam1,"lam1_old":K_OLD*N_B*D_I**2},
 "omega":{"mu_eff":w_eff,"mu_phys":w_phys,"K_I":K_I},
 "N_B":N_B,"f_195K":f}
json.dump(payload,open(OUT,"w"),ensure_ascii=False,indent=2)
print("saved",OUT)
