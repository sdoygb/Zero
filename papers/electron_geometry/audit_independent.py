#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Independent audit of every number in _staging/paper/electron_geometry_en.md.

Second implementation: does NOT import or copy the derivation scripts.
- alpha: 2D Newton on (theta_M, theta_C) instead of the quadratic formula.
- mass ratios: DFT-closed-form cross-check vs direct substitution.
- a_e: mpmath high precision, independent of zb157.
"""
import math
from mpmath import mp, mpf, sin, cos, sqrt, asin, findroot, pi

mp.dps = 50
PASS = []
def check(name, cond, detail=""):
    PASS.append((name, bool(cond), detail)); print(f"[{'PASS' if cond else 'FAIL'}] {name}  {detail}")

# ---------- 1. alpha: independent 2D Newton ----------
kap = 2*cos(pi/12 - mpf(2)/9)
def Sfun(tM, tC):
    tI = pi/2 - tM - tC
    return (1/sin(tM)**2 + 1/sin(tC)**2 + 1/sin(tI)**2
            + 1/(sin(tM)*sin(tC)) + 1/(sin(tM)*sin(tI)) + 1/(sin(tC)*sin(tI)))
def F(tM, tC):
    tI = pi/2 - tM - tC
    return (Sfun(tM, tC) - 137, tC**2 - kap*tM*tI)
# Newton with numerical Jacobian
x = [mpf('1.01'), mpf('0.456')]
for it in range(60):
    f0, f1 = F(x[0], x[1])
    h = mpf('1e-25')
    f0a, f1a = F(x[0]+h, x[1]); f0b, f1b = F(x[0], x[1]+h)
    J = [[(f0a-f0)/h, (f0b-f0)/h], [(f1a-f1)/h, (f1b-f1)/h]]
    det = J[0][0]*J[1][1] - J[0][1]*J[1][0]
    dx0 = (-f0*J[1][1] + f1*J[0][1])/det
    dx1 = (-f1*J[0][0] + f0*J[1][0])/det
    x = [x[0]+dx0, x[1]+dx1]
    if abs(dx0) < mpf('1e-45') and abs(dx1) < mpf('1e-45'):
        break
tM, tC = x
tI = pi/2 - tM - tC
check("三角度系统 2D Newton 收敛（S=137, 约束成立）",
      abs(Sfun(tM, tC)-137) < mpf('1e-40') and abs(tC**2 - kap*tM*tI) < mpf('1e-40'),
      f"S-137={mp.nstr(Sfun(tM,tC)-137,3)}")
dxi = mpf(1)/57624
S_sh = Sfun(tM, tC + dxi)  # 位移：theta_C + dxi, theta_I - dxi（theta_M 不变）
inv_alpha = S_sh
check("alpha^-1 = 137.03599914（独立解）", abs(inv_alpha - mpf('137.035999084'))/mpf('137') < mpf('1e-9'),
      f"{mp.nstr(inv_alpha, 12)} vs exp 137.035999084")

# ---------- 2. mass ratios: direct vs DFT closed form ----------
b = sqrt(2); d0 = mpf(2)/9
th0 = 2*pi/3 + d0
mm = [ (1 + b*cos(th0 + 2*pi/3*(n-1)))**2 for n in range(1,4) ]
r_mu_direct = mm[1]/mm[0]; r_tau_direct = mm[2]/mm[0]
# DFT closed form from experimental masses, then reconstruct
me_, mmu_, mtau_ = mpf('0.51099895'), mpf('105.6583755'), mpf('1776.86')
s = [sqrt(me_), sqrt(mmu_), sqrt(mtau_)]
i_ = mp.sqrt(-1)
sh = [sum(s[k]*mp.e**(-2*pi*i_*n*k/3) for k in range(3))/3 for n in range(3)]
theta_dft = mp.arg(sh[1])
d0_raw = theta_dft - 2*pi/3
kk = mp.nint((d0_raw - d0)/(2*pi/3))   # 取与 2/9 最接近的等价类
d0_dft = d0_raw - kk*(2*pi/3)
check("DFT 闭式反解 delta0 与 2/9 差 7.4e-6 rad",
      abs(d0_dft - d0) < mpf('1e-4'),
      f"d0_dft-2/9 = {mp.nstr(d0_dft-d0, 6)}")
# 用 DFT 反解的相位重建质量比
th0_dft = 2*pi/3 + d0_dft
md = [ (1 + b*cos(th0_dft + 2*pi/3*(n-1)))**2 for n in range(1,4) ]
# d0 差 7.4e-6 rad，敏感度 ~60/rad => 比值差 ~4.4e-4，容差取 1e-3
check("DFT 相位重建质量比 ≈ 直接代入（相对差 < 1e-3）",
      abs(md[1]/md[0]/r_mu_direct - 1) < mpf('1e-3'),
      f"{mp.nstr(md[1]/md[0], 8)} vs {mp.nstr(r_mu_direct, 8)}  rel={mp.nstr(md[1]/md[0]/r_mu_direct-1,3)}")
check("m_mu/m_e = 206.7703", abs(r_mu_direct - mpf('206.7703')) < mpf('0.001'),
      f"{mp.nstr(r_mu_direct, 8)}")
check("m_tau/m_e = 3477.47", abs(r_tau_direct - mpf('3477.47')) < mpf('0.01'),
      f"{mp.nstr(r_tau_direct, 8)}")
# Koide
Q = sum(mm)/(sum(sqrt(x) for x in mm))**2
check("Koide Q = 2/3（精确）", abs(Q - mpf(2)/3) < mpf('1e-30'), f"{mp.nstr(Q, 12)}")

# ---------- 3. a_e ----------
thM_a, thC_a, thI_a = mpf('57.930484096839638334')*pi/180, mpf('26.158812994567658953')*pi/180, mpf('5.9107029085927027128')*pi/180
ae = sin(thC_a)*sin(thI_a)/(2*pi*cos(thM_a)*sqrt(mpf('137.03599914')))
check("a_e = 1.1625144e-3", abs(ae - mpf('1.1625144e-3')) < mpf('1e-9'),
      f"{mp.nstr(ae, 10)}")
check("a_e 与实测差 0.25%", abs((ae/mpf('1.1596522e-3') - 1) - mpf('0.002468')) < mpf('1e-4'),
      f"{mp.nstr(ae/mpf('1.1596522e-3')-1, 6)}")

# ---------- 4. sensitivity ----------
def ratios(dd):
    t = 2*pi/3 + dd
    m = [ (1 + b*cos(t + 2*pi/3*(n-1)))**2 for n in range(1,4) ]
    return m[1]/m[0], m[2]/m[0]
ra = ratios(d0 + mpf('1e-3')); rb = ratios(d0 - mpf('1e-3'))
sens = (ra[0] - rb[0])/2 / r_mu_direct
check("delta0 变 1e-3 → m_mu/m_e 变 ~6%", abs(sens - mpf('0.06')) < mpf('0.02'),
      f"{mp.nstr(sens*100, 4)}%")

# ---------- 5. running magnitude (paper §7.3) ----------
alpha0 = mpf('7.2973525693e-3')
lnq = mp.log((mpf('91.1876')/mpf('0.51099895e-3'))**2)
inv_lepton = 1/(alpha0/(1 - alpha0/(3*pi)*lnq))
check("跑动轻子一圈给 134.5", abs(inv_lepton - mpf('134.5')) < 1,
      f"{mp.nstr(inv_lepton, 6)}")
check("与 137.036 差 1.9%", abs((mpf('137.036')-inv_lepton)/mpf('137.036') - mpf('0.019')) < mpf('0.003'),
      f"{mp.nstr((mpf('137.036')-inv_lepton)/mpf('137.036')*100, 4)}%")

print("="*60)
nf = sum(1 for _, c, _ in PASS if not c)
print(f"合计 {len(PASS)} 项：PASS {len(PASS)-nf} / FAIL {nf}")
