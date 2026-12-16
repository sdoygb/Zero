#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Independence audit for the quark paper.

Question addressed: the abstract claims "five independent numbers ... none is
adjusted".  This script counts, from the paper's own formulas, how many of the
five carry information that is not (a) fitted, (b) algebraically identical to
another of the five, or (c) an integer multiplier chosen after the fact.

Run:  python3 audit_independence.py
Writes nothing; prints a table.  Independent of verify_quark_paper.py (different
constants path: CODATA 2022 values typed in directly, no scipy).
"""

import math

# ---------------------------------------------------------------- constants
th = math.pi / 12 - 2 / 9          # theta_kappa, rad
th2 = th * th
th4 = th2 * th2
s5, s2 = math.sqrt(5), math.sqrt(2)

m_p = 938.27208816                 # MeV, CODATA
g_p = 5.5856946893
m_e = 0.51099895000                # MeV
ratio_exp = m_p / m_e              # 1836.152 673 ...

N = 784.5                          # cell count used by the companion paper
v = 246.21965                      # GeV, (sqrt2 G_F)^(-1/2)
A2 = v * 1000.0 / N                # mass unit, MeV

M_e = 1 + s2 * math.cos(2 * math.pi / 3 + 2 / 9)
X0_m = 3 * A2                      # leading proton mass
X0_g = 6 * math.cos(math.pi / 12) ** 2   # leading proton g-factor

def rel(x, y):
    return (x - y) / y

print("== 0. inputs as the paper states them ==")
print(f"  theta_kappa      = {th:.12f}")
print(f"  A^2 = v/784.5    = {A2:.6f} MeV   (paper: 313.856)")
print(f"  M_e              = {M_e:.12f}")
print()

# ------------------------------------------------- 1. A^2 sets the scale
# With A^2 free, m_p fixes A^2 and m_e is then predicted, or vice versa: one
# datum, one parameter.  Only the N-free ratio is a prediction.
A2_m = m_p / (3 * (1 - s5 * th2))
A2_e = m_e / M_e ** 2
print("== 1. the scale is one fitted number, not a prediction ==")
print(f"  A^2 required by m_p = {A2_m:.6f}")
print(f"  A^2 required by m_e = {A2_e:.6f}")
print(f"  adopted (v/784.5)   = {A2:.6f}   ->  m_e dev {rel(A2*M_e**2, m_e):+.2e},"
      f"  m_p dev {rel(3*A2*(1-s5*th2), m_p):+.2e}")
print(f"  ratio of the two requirements: {A2_m/A2_e:.9f}"
      f"  -> N would have to be {N*(A2/A2_m):.4f} for m_p, {N*(A2/A2_e):.4f} for m_e")
print()

# --------------------------------------- 2. the one N-free prediction: ratio
pred_ratio = 3 * (1 - s5 * th2) / M_e ** 2
print("== 2. N-free predictions (these are the whole test) ==")
print(f"  m_p/m_e   predicted {pred_ratio:.6f}   measured {ratio_exp:.6f}"
      f"   dev {rel(pred_ratio, ratio_exp):+.2e}")
pred_g = X0_g * (1 - s2 * th2)
print(f"  g_p       predicted {pred_g:.6f}   measured {g_p:.6f}"
      f"   dev {rel(pred_g, g_p):+.2e}")
print()

# ------------------------------------------- 3. q_slot is a re-reading of m_p
q = A2 * s5 * th2
deficit = (3 * A2 - 3 * A2 * (1 - s5 * th2)) / 3
print("== 3. q_slot carries no information of its own ==")
print(f"  q_slot                     = {q:.9f}")
print(f"  (3 A^2 - m_p^formula)/3    = {deficit:.9f}")
print(f"  identical: {abs(q-deficit) < 1e-12}"
      "   (q_slot IS the per-quark deficit of the proton formula)")
print(f"  so the two 'nuclear anchors' test m_p's 0.35% deficit, not new data;")
print(f"  the second one additionally chooses n = 8.")
print()

# --------------------------------------- 4. coefficients the data require
c_m_req = (1 - m_p / (3 * A2)) / th2
c_g_req = (1 - g_p / (6 * math.cos(math.pi / 12) ** 2)) / th2
print("== 4. what the data force ==")
print(f"  c_m required = {c_m_req:.6f}   sqrt5 = {s5:.6f}   diff {c_m_req-s5:+.2e}"
      f"  ({abs(c_m_req-s5)/s5:.2%})")
print(f"  c_g required = {c_g_req:.6f}   sqrt2 = {s2:.6f}   diff {c_g_req-s2:+.2e}"
      f"  ({abs(c_g_req-s2)/s2:.2%})")
print("  -> the two surds are reproduced to 0.10% and 0.15%, i.e. to three")
print("     digits, not to the 1e-6 of the headline numbers.")
print()
print("  why the headline 1e-6 is not extra evidence:")
print("    dev = (c_required - c_surd) * theta^2  exactly, so")
print(f"    g_p: {(c_g_req-s2)*th2:+.3e}  vs printed dev {rel(pred_g,g_p):+.3e}")
print(f"    m_p: {(c_m_req-s5)*th2:+.3e}  vs printed dev {rel(3*A2*(1-s5*th2),m_p):+.3e}"
      "   (A^2 = v/784.5)")
print("    the 1e-6 is the 1e-3 coefficient mismatch attenuated by theta^2.")
print("    the informative statement is at 1e-3, not 1e-6.")
print()

# ------------------------------------------------ 5. the neutron is excluded
g_n = -3.82608545
lead_n = -4.0                      # SU(6): mu_n = -2 -> g_n = -4
pred_n = lead_n * (1 - s2 * th2)
print("== 5. the moment formula is flavour-blind ==")
print(f"  formula uses three identical constituent moments (2 each) -> mu_n = +3")
print(f"  SU(6) leading value -4 with the same correction: {pred_n:.6f}"
      f"   measured {g_n:.6f}   dev {rel(pred_n, g_n):+.2%}")
print("  -> a 4.3% miss on the neutron against a 3.4e-6 hit on the proton:")
print("     the moment section is a coincidence with the SU(6) proton value,")
print("     not a calculation of a magnetic moment.")
print()

# ------------------------------------------------ 6. how many knobs per target
# Each multiplicative factor is a structural claim drawn from a small menu.
knobs = {
    "m_p (given A^2)":  ["sqrt(Lambda^2-k0^2) = sqrt5"],
    "g_p":              ["cos^2(pi/12)", "sqrt(k0) = sqrt2"],
}
print("== 6. factor count per target ==")
for k, v_ in knobs.items():
    print(f"  {k:16s} {len(v_)} placed factors: {', '.join(v_)}")
print("  m_p: 1 placed factor on an externally fixed A^2 -> no redundancy")
print("  g_p: 2 placed factors on the imported SU(6) leading value 6 -> one redundant fit")
print()

# ------------------------------------------------ 7. information bookkeeping
# A target matched to relative precision eps carries log2(1/eps) bits.
# A structural choice from a menu of size n costs log2(n) bits.
eps = 1e-5
bits_data = math.log2(1 / eps)
print("== 7. bits ==")
print(f"  one number at 1e-5 -> {bits_data:.1f} bits;  two such numbers -> {2*bits_data:.1f} bits")
for menu in (6, 10, 20):
    print(f"  a choice from a {menu:2d}-element menu costs {math.log2(menu):.1f} bits"
          f"  ->  3 choices {3*math.log2(menu):.1f} bits, 6 choices {6*math.log2(menu):.1f} bits")
print("  the paper places ~3 structural choices (sqrt5, cos^2(pi/12), sqrt2)")
print("  against ~34 bits of data, so ~24 bits of genuine content IF the menus")
print("  were fixed in advance.  The paper does not claim they were.")
print()

# ------------------------------------------------ 8. nuclear table, recounted
BA = {"2H": 1.1123, "3H": 2.8273, "3He": 2.5727, "4He": 7.0739, "6Li": 5.3323,
      "12C": 7.6801, "16O": 7.9762, "56Fe": 8.7903, "62Ni": 8.7946}
print("== 8. nuclear table: free integer per nucleus ==")
near = 0
for k, v_ in BA.items():
    n = round(v_ / q)
    dev = v_ / (n * q) - 1
    if abs(dev) < 0.01:
        near += 1
    print(f"  {k:5s} B/A/q = {v_/q:6.3f}  n = {n}  dev = {dev:+.2%}")
print(f"  within 1%: {near}/{len(BA)}  (2H and 62Ni are where n=1 and n=8 were read off)")
