#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verification for the quark paper: every number quoted in the text."""
import numpy as np

PASS = 0; FAIL = 0
def ok(name, cond, detail=""):
    global PASS, FAIL
    if cond: PASS += 1; print(f"PASS  {name}  {detail}")
    else:    FAIL += 1; print(f"FAIL  {name}  {detail}")

A2 = 313.856          # MeV
th_kappa = np.pi/12 - 2/9
q_slot = A2*np.sqrt(5)*th_kappa**2
m_p_exp = 938.2721

ok("theta_kappa", abs(th_kappa - 0.0395772) < 1e-6, f"{th_kappa:.7f} rad")
ok("theta_kappa^2", abs(th_kappa**2 - 0.00156635) < 1e-8, f"{th_kappa**2:.9f}")
ok("q_slot", abs(q_slot - 1.099271) < 1e-5, f"{q_slot:.6f} MeV")

m_p = 3*A2 - 3*q_slot
ok("m_p = 3A^2-3q", abs(m_p - 938.2702) < 1e-3, f"{m_p:.4f} MeV")
ok("m_p rel dev", abs((m_p - m_p_exp)/m_p_exp - (-2.039e-6)) < 1e-8,
   f"{(m_p-m_p_exp)/m_p_exp:.3e}")

# anchors
ok("1q_slot vs B/A(2H)", abs(q_slot - 1.0993) < 1e-3, f"{q_slot:.4f} vs B/A=1.1123")
ok("8q_slot vs B/A peak", abs(8*q_slot - 8.7942) < 1e-3, f"{8*q_slot:.4f} vs 8.7946")
# light-nuclei boundary table
BA = {"2H":1.1123,"3H":2.8273,"3He":2.5727,"4He":7.0739,"6Li":5.3323,
      "12C":7.6801,"16O":7.9762,"56Fe":8.7903,"62Ni":8.7946}
ratios = {k: v/q_slot for k,v in BA.items()}
ok("2H within 2% of 1q", abs(ratios["2H"]-1) < 0.02, f"{ratios['2H']:.4f}")
ok("62Ni within 0.1% of 8q", abs(ratios["62Ni"]-8)/8 < 1e-3, f"{ratios['62Ni']:.4f}")
ok("light nuclei deviate (honest)", ratios["3H"]-3 < -0.1 and ratios["3He"]-2 > 0.1,
   f"3H {ratios['3H']:.3f}, 3He {ratios['3He']:.3f}")

# magnetic moment
g_p = 6*np.cos(np.pi/12)**2*(1-np.sqrt(2)*th_kappa**2)
ok("g_p", abs(g_p - 5.5857) < 1e-3, f"{g_p:.6f} vs 5.58569")

# m_e/m_p
M_e = 1 + np.sqrt(2)*np.cos(2*np.pi/3 + 2/9)
ratio = M_e**2/(3*(1-np.sqrt(5)*th_kappa**2))
ok("m_e/m_p", abs(ratio/5.44617e-4 - 1) < 1e-3, f"{ratio:.6e}")

# quark amplitude fits
from scipy.optimize import minimize, minimize_scalar
def fit(m, A=None):
    r = np.sqrt(np.asarray(m, float)); best = None
    def cost(t0):
        M = 1 + A*np.cos(t0 + 2*np.pi*np.arange(3)/3)
        s = (r/M).sum()/3.0
        return np.sum(((r - s*M)/(s*M))**2)
    for st in np.linspace(0, 2*np.pi, 24):
        res = minimize_scalar(cost, bounds=(st, st+2*np.pi/3), method='bounded')
        if best is None or res.fun < best[0]: best = (res.fun, res.x)
    return best

up = [2.16, 1270.0, 172690.0]; dn = [4.67, 93.4, 4180.0]
for name, m in [("up", up), ("down", dn)]:
    res, t0 = fit(m, A=np.sqrt(2))
    ok(f"leptonic amplitude excluded-{name}", res > 1e-2, f"residual {res:.3e}")

# unified form
x0_m = 3*A2; c_m = np.sqrt(5)
x0_g = 6*np.cos(np.pi/12)**2; c_g = np.sqrt(2)
ok("unified form m_p", abs(x0_m*(1-c_m*th_kappa**2) - (3*A2-3*q_slot)) < 1e-9,
   f"{x0_m*(1-c_m*th_kappa**2):.6f}")
ok("unified form g_p", abs(x0_g*(1-c_g*th_kappa**2) - g_p) < 1e-9,
   f"{x0_g*(1-c_g*th_kappa**2):.6f}")
ok("c_m = sqrt(Lambda^2-k0^2)", abs(np.sqrt(3**2-2**2) - c_m) < 1e-12, "sqrt5")
ok("c_g = sqrt(k0)", abs(np.sqrt(2) - c_g) < 1e-12, "sqrt2")
ratio = np.sqrt(5/2)*(1-c_g*th_kappa**2)/(1-c_m*th_kappa**2)
ok("joint test ratio", abs(ratio - 1.5832) < 1e-3, f"{ratio:.4f}")

# residual analysis (CODATA precision values)
mp_codata = 938.27208816
gp_codata = 5.5856946893
dev_m = (m_p - mp_codata)/mp_codata
dev_g = (g_p - gp_codata)/gp_codata
ok("dev_m sign", dev_m < 0, f"{dev_m:.2e}")
ok("dev_g sign", dev_g < 0, f"{dev_g:.2e}")
ok("ratio != 1.5832 (falsified)", abs(dev_m/dev_g - 1.5832) > 0.5,
   f"observed {dev_m/dev_g:.3f}")
ok("theta^4 order", abs(th_kappa**4/abs(dev_m) - 1) < 0.5,
   f"theta^4 = {th_kappa**4:.2e} vs |dev_m| = {abs(dev_m):.2e}")

# theta^4 extension
c2m = ((mp_codata/(3*A2)) - 1 + np.sqrt(5)*th_kappa**2)/th_kappa**4
c2g = ((gp_codata/(6*np.cos(np.pi/12)**2)) - 1 + np.sqrt(2)*th_kappa**2)/th_kappa**4
ok("c2_m O(1)", 0.1 < c2m < 10, f"{c2m:.4f}")
ok("c2_g O(1)", 0.1 < c2g < 10, f"{c2g:.4f}")
ok("c2 same sign", c2m*c2g > 0, f"both {'positive' if c2m>0 else 'negative'}")
ok("c2_m not sqrt(2/3)", abs(c2m-np.sqrt(2/3)) > 1e-3, f"{abs(c2m-np.sqrt(2/3)):.4f}")
ok("c2_g not sqrt2", abs(c2g-np.sqrt(2)) > 1e-3, f"{abs(c2g-np.sqrt(2)):.4f}")

print(f"\n合计：PASS {PASS} ｜ FAIL {FAIL}")
