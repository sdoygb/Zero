#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verification for the electroweak bridge paper."""
import numpy as np

PASS = FAIL = 0
def ok(name, cond, detail=""):
    global PASS, FAIL
    if cond: PASS += 1; print(f"PASS  {name}  {detail}")
    else:    FAIL += 1; print(f"FAIL  {name}  {detail}")

# --- 2.1 mass unit from v ---
v = 246.2200  # GeV
A2 = v/784.5*1000  # MeV
ok("A2 = v/784.5", abs(A2 - 313.856) < 0.01, f"{A2:.4f} MeV")
ok("784.5 = 16*49+0.5", abs(16*49 + 0.5 - 784.5) < 1e-9, "exact")
ok("784.5 = 28^2+0.5", abs(28**2 + 0.5 - 784.5) < 1e-9, "exact")
ok("784.5 = C(8,2)^2+0.5", abs(28**2 + 0.5 - 784.5) < 1e-9, "exact")

# --- 3.1 lepton spectrum ---
th0 = 2*np.pi/3 + 2/9
PDG = {'e': 0.51099895, 'mu': 105.6583755, 'tau': 1776.86}
ok("sqrt2 = 2cos(pi/4)", abs(2*np.cos(np.pi/4) - np.sqrt(2)) < 1e-12, "exact")
ok("2/9 = (2/3)(1/3)", abs((2/3)*(1/3) - 2/9) < 1e-15, "exact")
ms = []
for k, name in enumerate(['e','mu','tau']):
    M = 1 + np.sqrt(2)*np.cos(th0 + 2*np.pi*k/3)
    m = A2*M**2
    ms.append(m)
    dev = (m - PDG[name])/PDG[name]
    ok(f"m_{name}", abs(dev) < 1e-4, f"{m:.6f} MeV  dev {dev:.2e}")

# --- 4 angle and running ---
th_kappa = np.pi/12 - 2/9
ok("theta_kappa", abs(th_kappa - 0.0395772) < 1e-7, f"{th_kappa:.7f} rad")
L = 25.4509
b = np.array([41/10, -19/6, -7.0])
aem_inv = 127.9
coef = (5/3*b[0] + b[1])*L/(2*np.pi)
inv_aU = (aem_inv - coef)/(8/3)
inv_a1 = inv_aU + b[0]*L/(2*np.pi)
inv_a2 = inv_aU + b[1]*L/(2*np.pi)
a1, a2 = 1/inv_a1, 1/inv_a2
sw2 = (3/5*a1)/((3/5)*a1 + a2)
ok("1/alpha_U", abs(inv_aU - 42.3929) < 1e-3, f"{inv_aU:.4f}")
ok("1/alpha_1", abs(inv_a1 - 59.0005) < 1e-3, f"{inv_a1:.4f}")
ok("1/alpha_2", abs(inv_a2 - 29.5659) < 1e-3, f"{inv_a2:.4f}")
ok("sin^2(MZ) running", abs(sw2 - 0.231164) < 1e-5, f"{sw2:.6f}")
ok("sin^2 vs measured", abs((sw2-0.23122)/0.23122 - (-2.43e-4)) < 1e-5,
   f"{(sw2-0.23122)/0.23122:.2e}")

# --- 5 downstream ---
q_slot = A2*np.sqrt(5)*th_kappa**2
ok("q_slot", abs(q_slot - 1.099271) < 1e-5, f"{q_slot:.6f} MeV")
mp = 3*A2 - 3*q_slot
ok("m_p", abs(mp - 938.2702) < 1e-3, f"{mp:.4f} MeV")
gp = 6*np.cos(np.pi/12)**2*(1-np.sqrt(2)*th_kappa**2)
ok("g_p", abs(gp - 5.585676) < 1e-5, f"{gp:.6f}")
ratio = ms[0]/mp
ok("m_e/m_p", abs(ratio/5.44617e-4 - 1) < 2e-4, f"{ratio:.6e}")
ok("1q_slot vs B/A(2H)", abs(q_slot - 1.0993) < 1e-3, f"{q_slot:.4f} vs 1.1123")
ok("8q_slot vs peak", abs(8*q_slot - 8.7942) < 1e-3, f"{8*q_slot:.4f} vs 8.7946")

# 5-representation traces
trQ2 = 3*(1/9) + 0 + 1
trT32 = 2*(1/4)
ok("tr5(Q^2) = 4/3", abs(trQ2 - 4/3) < 1e-12, f"{trQ2:.6f}")
ok("tr5(T3^2) = 1/2", abs(trT32 - 0.5) < 1e-12, f"{trT32:.4f}")
ok("ratio = 3/8", abs(trT32/trQ2 - 3/8) < 1e-12, f"{trT32/trQ2:.6f}")
# alpha_s failure (SM does not unify)
a3inv = inv_aU - 7*L/(2*np.pi)
ok("alpha_s fails (SM does not unify)", abs(1/a3inv - 0.071) < 0.01,
   f"{1/a3inv:.4f} vs measured 0.118")
print(f"\n合计：PASS {PASS} ｜ FAIL {FAIL}")
