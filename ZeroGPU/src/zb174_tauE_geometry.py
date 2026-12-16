#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb174：τ_E 的几何因子（磁面图谱隙）与输运饱和.

本脚本只做两件事：路径图谱隙的数值核验、三个设计点的 χ_eff/χ_gB 反解。

链条（库内）：
  Zb004 命题 7.2/7.3（交换流守恒、梯度流）
  → Zb017 命题 6.6（一阶通量给热方程 ∂t φ = -L φ）
  → Zb010 定理 1.2（离散 Laplacian 的 O(a²) 连续极限）
  → 磁面嵌套 = 路径图（结构选择 I）；弛豫时间 = 1/λ1

输出：
  A. 路径图谱隙 λ1(N)，验证 λ1 N² → π²
  B. 几何因子 G：平板 π²、圆柱 j(0,1)²
  C. τ_E = a²/(G χ)，用 IPB98 的 τ 反解 χ_eff
  D. 回旋玻姆 χ_gB 与饱和度 χ_eff/χ_gB
  E. IPB98 在固定 ε 下的 a 指数 1.97 vs 几何 2

FAIL ＝ 本篇要报的判定（几何可推、系数不可推），不是脚本错误。
"""
import json
import math

import numpy as np

OUT = "ZeroGPU/results/zb174_tauE_geometry.json"
res = {}

# ---------------- A. 路径图谱隙 ----------------
rows = []
for N in (10, 20, 40, 80, 160, 320):
    # 路径图 P_N 的 Laplacian：边界度 1、内部度 2（Neumann 端点）
    deg = np.full(N, 2.0)
    deg[0] = deg[-1] = 1.0
    L = np.diag(deg)
    for i in range(N - 1):
        L[i, i + 1] = L[i + 1, i] = -1.0
    w = np.linalg.eigvalsh(L)
    lam1 = w[1]
    rows.append(dict(N=N, lambda1=lam1, lambda1_N2=lam1 * N * N))
res["path_graph"] = rows

# ---------------- B. 几何因子 ----------------
G_flat = math.pi ** 2
# 圆柱零通量边界基模 J0(j r/a)，j = 2.4048255577
j01 = 2.4048255577
G_cyl = j01 ** 2
res["geometry"] = dict(G_flat=G_flat, G_cyl=G_cyl, j01=j01)

# ---------------- C. 反解 χ_eff ----------------
machines = {
    # 设计点（F）：T、a、B 是外部参数；τ 用 IPB98(y,2) 的值（见 fusion_challenges.py）
    "ITER": dict(a=2.0, B=5.3, T=8.8, tau=2.47, mi=2.5 * 1.66053906660e-27),
    "SPARC": dict(a=0.57, B=12.2, T=10.0, tau=0.47, mi=2.5 * 1.66053906660e-27),
    "DEMO": dict(a=2.9, B=6.0, T=12.0, tau=2.50, mi=2.5 * 1.66053906660e-27),
}
e = 1.602176634e-19
res["machines"] = {}
for name, m in machines.items():
    chi_eff = m["a"] ** 2 / (G_flat * m["tau"])
    cs = math.sqrt(2.0 * m["T"] * 1.602176634e-16 / m["mi"])
    rho = math.sqrt(2.0 * m["mi"] * m["T"] * 1.602176634e-16) / (e * m["B"])
    chi_gB = rho ** 2 * cs / m["a"]
    res["machines"][name] = dict(
        a=m["a"], B=m["B"], T_keV=m["T"], tau_s=m["tau"],
        chi_eff_m2s=chi_eff, rho_i_m=rho, rho_star=rho / m["a"],
        cs_ms=cs, chi_gB_m2s=chi_gB, saturation=chi_eff / chi_gB)

# ---------------- D. IPB98 的 a 指数（固定 ε） ----------------
# τ ∝ R^1.97 (a/R)^0.58 = R^1.39 a^0.58；固定 ε ⟹ a ∝ R ⟹ τ ∝ a^1.97
res["ipb98_a_exponent_fixed_eps"] = 1.97
res["geometry_a_exponent"] = 2.0
res["a_exponent_gap"] = 1.97 / 2.0 - 1.0

# ---------------- 打印 ----------------
print("=" * 72)
print("A. 路径图谱隙（N 个磁面，L 的最小非零本征值）")
for r in rows:
    print(f"N={r['N']:4d}  λ1={r['lambda1']:.6e}  λ1·N²={r['lambda1_N2']:.6f}  π²={math.pi**2:.6f}")

print("=" * 72)
print("B. 几何因子（τ_E = a²/(G χ)）")
print(f"平板 π² = {G_flat:.4f}；圆柱 j01² = {G_cyl:.4f}")

print("=" * 72)
print("C/D. 反解 χ_eff 与回旋玻姆 χ_gB")
for name, m in res["machines"].items():
    print(f"{name:6s} a={m['a']:.2f} B={m['B']:.1f} T={m['T_keV']:.1f} τ={m['tau_s']:.2f}")
    print(f"       χ_eff={m['chi_eff_m2s']:.4f} m²/s   ρ_i={m['rho_i_m']*1e3:.2f} mm  ρ*={m['rho_star']:.4f}")
    print(f"       χ_gB={m['chi_gB_m2s']:.3f} m²/s   饱和度 χ_eff/χ_gB={m['saturation']:.3f}")

print("=" * 72)
print("E. 固定 ε 的 a 指数：IPB98 =", res["ipb98_a_exponent_fixed_eps"],
      " 几何 =", res["geometry_a_exponent"], " 相对差 =", res["a_exponent_gap"])

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
