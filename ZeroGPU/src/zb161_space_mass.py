#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb161：空间与质量的反比——四组判据。

口径：PASS = 判据成立；判定 = 该形态不成立（本篇要报的结论）。
"""
import numpy as np

PASS = 0; JUDGE = 0
def ok(name, cond, detail=""):
    global PASS, JUDGE
    if cond: PASS += 1; print(f"PASS  {name}  {detail}")
    else:    JUDGE += 1; print(f"判定  {name}  {detail}")

hbarc = 197.32698   # MeV fm
a = 273.34          # fm  (舞台格距, Zb005)
m_p = 938.272

# ---------- 判据组 1：恒等关系 xi*m = hbar c ----------
for lam1 in [0.01, 0.1, 1.0, 10.0]:
    xi  = a/np.sqrt(lam1)          # 关联长度
    mg  = hbarc*np.sqrt(lam1)/a    # 质量间隙
    ok(f"xi*m=hbarc (lam1={lam1})", abs(xi*mg - hbarc) < 1e-9,
       f"{xi*mg:.6f} vs {hbarc:.6f}")

# ---------- 判据组 2：L>a 时 m_eff 严格递减 ----------
def m_eff(L, m=0.0):
    q = np.pi/L
    lam = 6.0/a**2 * (1 - np.cos(a*q)) * hbarc**2   # MeV^2
    return np.sqrt(lam + m**2)

Ls = np.linspace(1.01*a, 20*a, 2000)
vals = np.array([m_eff(L) for L in Ls])
ok("无质量模 L>a 单调递减", np.all(np.diff(vals) < 0),
   f"端点 {vals[0]:.4f} -> {vals[-1]:.4f} MeV")

# ---------- 判据组 3：L<a 时反转 ----------
Ls2 = np.linspace(0.50*a, 0.99*a, 1000)
v2 = np.array([m_eff(L) for L in Ls2])
ok("L<a 时反转（L 增大 m 也增大）", np.all(np.diff(v2) > 0),
   f"端点 {v2[0]:.4f} -> {v2[-1]:.4f} MeV")

# ---------- 判据组 4：核子尺度落在反转区 ----------
r_p = 0.8414
lam_p = hbarc/m_p
ok("质子半径 << 格距", r_p/a < 1e-2, f"r_p/a = {r_p/a:.2e}")
ok("核子康普顿波长 << 格距", lam_p/a < 1e-3, f"lambda_p/a = {lam_p/a:.2e}")

print(f"\n合计：PASS {PASS} ｜ 判定 {JUDGE}")
