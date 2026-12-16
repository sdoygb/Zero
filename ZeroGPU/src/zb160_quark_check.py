#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb160：夸克与质子的四项空白——数值核验。

口径：PASS = 该判据成立；判定 = 该形态不成立（本篇要报的结论）。
"""
import numpy as np
from scipy.optimize import minimize_scalar

PASS = 0; JUDGE = 0
def ok(name, cond, detail=""):
    global PASS, JUDGE
    if cond: PASS += 1; print(f"PASS  {name}  {detail}")
    else:    JUDGE += 1; print(f"判定  {name}  {detail}")

hbar_c = 197.32698; m_p = 938.2721; m_n = 939.5654

def fit(m, A=None):
    """拟合 M(theta)=1+A cos(theta0+2pi k/3)。A=None 时 A 自由。"""
    r = np.sqrt(np.asarray(m, float)); best = None
    def cost_A(t0):
        M = 1 + A*np.cos(t0 + 2*np.pi*np.arange(3)/3)
        s = (r/M).sum()/3.0
        return np.sum(((r - s*M)/(s*M))**2)
    def cost_free(x):
        a, t0 = x
        M = 1 + a*np.cos(t0 + 2*np.pi*np.arange(3)/3)
        s = (r/M).sum()/3.0
        return np.sum(((r - s*M)/(s*M))**2)
    from scipy.optimize import minimize
    if A is None:
        for st in np.linspace(0, 2*np.pi, 12):
            res = minimize(cost_free, [1.6, st], method='Nelder-Mead',
                           options={'xatol':1e-13,'fatol':1e-18,'maxiter':20000})
            if best is None or res.fun < best[0]:
                best = (res.fun, res.x[0], res.x[1])
        return best
    for st in np.linspace(0, 2*np.pi, 24):
        res = minimize_scalar(cost_A, bounds=(st, st+2*np.pi/3), method='bounded',
                              options={'xatol':1e-13})
        if best is None or res.fun < best[0]: best = (res.fun, res.x)
    return best

lep = [0.51099895, 105.6583755, 1776.86]
up  = [2.16, 1270.0, 172690.0]
dn  = [4.67, 93.4, 4180.0]

# 判据组 1：自由 A 的等间距形式对三层都成立（2 参数配 3 数据，残差须极小）
for name, m in [("lepton", lep), ("up", up), ("down", dn)]:
    res, A, t0 = fit(m)
    ok(f"等间距-自由A-{name}", res < 1e-4,
       f"残差 {res:.2e}, A={A:.6f}, A^2={A*A:.6f}")

# 判据组 2：振幅不共用（A 取轻子的 sqrt2 时夸克失败）
for name, m in [("up", up), ("down", dn)]:
    res, t0 = fit(m, A=np.sqrt(2))
    ok(f"共用轻子振幅-sqrt2-{name}", res > 1e-3, f"残差 {res:.2e}")

# 判据组 3：A^2 与 Q_K 的关系是恒等式（不携带结构信息）
a2 = 2*(3*0.8333 - 1); q_back = (1 + a2/2)/3
ok("恒等式检查", abs(q_back - 0.8333) < 1e-9,
   "Q=(1+A^2/2)/3 与 A^2=2(3Q-1) 互为逆变换")

# 判据组 4：质子半径 = 4 倍康普顿波长（经验关系）
lam_p = hbar_c/m_p; r_p = 0.8414
ok("r_p=4*hbar c/m_p", abs(4*lam_p/r_p - 1) < 1e-3,
   f"4λ_p={4*lam_p:.6f} fm vs 实验 {r_p} fm")
ok("r_n=4*hbar c/m_n", abs(4*hbar_c/m_n/r_p - 1) < 5e-3,
   f"4λ_n={4*hbar_c/m_n:.6f} fm")

# 判据组 5：弦张力与格能的尺度失配
q_slot = 1.099271; a_lat = 273.34; A2m = 313.856; sigma_qcd = 900.0
for label, val in [("q_slot/a", q_slot/a_lat), ("A^2/a", A2m/a_lat),
                   ("q_slot/1fm", q_slot)]:
    ok(f"弦张力-{label}", sigma_qcd/val > 1e2,
       f"{val:.3e} MeV/fm，与 QCD 差 {sigma_qcd/val:.1e} 倍")

print(f"\n合计：PASS {PASS} ｜ 判定 {JUDGE}（判定＝本篇要报的结论）")
