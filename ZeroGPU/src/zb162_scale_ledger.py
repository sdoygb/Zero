#!/usr/bin/env python3
"""Zb162 尺度账：格距的档位、能带边、以及把 a 读成物理格距的代价。

口径：FAIL ＝ 本篇要报的判定（不是质量指标）。
  · 判据组 PASS    ：本篇引用/复算的恒等式与数值（应为全过）。
  · 判定组 CANDIDATE：把 a 读成物理格距时与观测的两条独立冲突——
                      它们本来就是「预期形态不成立」，故计为判定，不计为失败。

数值口径：hbar c = 197.3269804 MeV·fm，c = 2.99792458e8 m/s，
G_obs = 6.67430e-11，l_P = 1.616255e-35 m（CODATA 2018）。
"""

import json
import math
import os

HBARC = 197.3269804          # MeV·fm
C_LIGHT = 2.99792458e8       # m/s
V_EW = 246.2205e3            # MeV（弱电真空期望值）
A2 = V_EW / 784.5            # MeV（质量单元，Zb065）
PURE = 434.7536              # 2π/(M_e² λ_e)（Zb005 命题 4.2′、Zb039 定理 6.3）
G_OBS = 6.67430e-11          # m³ kg⁻¹ s⁻²
L_PLANCK = 1.616255e-35      # m
HBAR = 1.054571817e-34       # J·s

out = {"constants": {}, "criteria": [], "verdicts": []}


def crit(name, ok, detail):
    out["criteria"].append({"name": name, "pass": bool(ok), "detail": detail})
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def verdict(name, detail):
    out["verdicts"].append({"name": name, "detail": detail})
    print(f"[判定] {name}: {detail}")


# ---------------------------------------------------------------- §1 锚链
a_fm = PURE * HBARC / A2                     # 格距，fm
a_m = a_fm * 1e-15
E_a = HBARC / a_fm                           # ħc/a，MeV
t_a = a_m / C_LIGHT                          # 一步的时间，s
out["constants"].update(
    a_fm=a_fm, a_m=a_m, A2_MeV=A2, E_a_MeV=E_a, t_a_s=t_a,
    hbar_c=HBARC, pure=PURE, v_gev=V_EW / 1e3,
)
crit("a = c_a ħc/A² 复算到 273.34 fm", abs(a_fm - 273.34) < 0.02,
     f"a = {a_fm:.4f} fm；ħc/A² = {HBARC / A2:.5f} fm；纯数 = {PURE}")
crit("ħc/a 复算到 0.7219 MeV", abs(E_a - 0.72191) < 1e-4,
     f"ħc/a = {E_a:.6f} MeV；一步的时间 t_a = {t_a:.4e} s")

# ---------------------------------------------- §2 色散：相对修正与带边
# 一维（Zb005 定理 2.2）：ω² = (4c²/a²) sin²(aq/2)
# 三维对角（夸克篇 定理 7.3 的形式）：ω² = (6c²/a²)(1-cos aq)
# 两者在 aq≪1 时的相对修正相同：ω² = c²q²·N·(1 - (aq)²/12 + ...)，N=1 或 3。
for label, x in (("1D", 0.0), ("3D-diag", 0.0)):
    pass


def ph_velocity_ratio(x):
    """一维的 v_ph/c = sin(x/2)/(x/2)；x = a q。"""
    h = x / 2.0
    return 1.0 if h == 0 else math.sin(h) / h


def rel_correction_omega2(x):
    """ω² 的相对修正：1 - 4sin²(x/2)/x² = 1 - (aq)²/12 + ...

    写成 4sin²(x/2)/x² 而不用 1-cos x：后者在 x≪1 时相消（1-cos 1e-4 只有
    5e-9，双精度的 1e-16 相对误差被放大成一阶噪声）。
    """
    h = x / 2.0
    s = 1.0 if h == 0 else math.sin(h) / h
    return 1.0 - s * s


# 小 x 极限的系数：ω² 的 1/12，v_ph 的 1/24（同一展开的两面）
x0 = 1e-4
c_omega2 = rel_correction_omega2(x0) / (x0 ** 2)
c_vph = (1.0 - ph_velocity_ratio(x0)) / (x0 ** 2)
crit("ω² 的修正系数 = 1/12（与 Zb010 定理 1.2 同源）", abs(c_omega2 - 1 / 12) < 1e-6,
     f"拟合 = {c_omega2:.8f}，1/12 = {1/12:.8f}")
crit("v_ph 的修正系数 = 1/24（Zb095 命题 9.3）", abs(c_vph - 1 / 24) < 1e-6,
     f"拟合 = {c_vph:.8f}，1/24 = {1/24:.8f}")

E_edge_axis = 2.0 * E_a          # q = π/a 沿坐标轴：ω = 2c/a
E_edge_corner = math.sqrt(12.0) * E_a
p_max_axis = math.pi * E_a       # MeV/c
out["constants"].update(
    E_edge_axis_MeV=E_edge_axis, E_edge_corner_MeV=E_edge_corner,
    p_max_axis_MeV=p_max_axis,
)
crit("带边（沿坐标轴）复算到 1.4438 MeV", abs(E_edge_axis - 1.44382) < 1e-4,
     f"2ħc/a = {E_edge_axis:.5f} MeV；角落 √12·ħc/a = {E_edge_corner:.5f} MeV；"
     f"单轴动量上限 πħ/a = {p_max_axis:.4f} MeV/c")

# ---------------------------------------------- §3 判定组：物理 a 的两条冲突
# (i) 能带：a 若物理，1 MeV 光子已在带边附近，相速度显著小于 c
E_photon = 1.0                   # MeV
q_photon = E_photon / HBARC      # fm⁻¹
x_photon = q_photon * a_fm
ratio_1MeV = ph_velocity_ratio(x_photon)
out["constants"].update(
    x_1MeV=x_photon, vph_over_c_1MeV=ratio_1MeV,
)
verdict("能带（1 MeV 光子）",
        f"aq = {x_photon:.4f}，v_ph/c = {ratio_1MeV:.4f}（偏离 {100*(1-ratio_1MeV):.1f}%）；"
        f"带边 2ħc/a = {E_edge_axis:.3f} MeV")

# 1% 偏离对应的光子能量（解 sin(x/2)/(x/2) = 0.99）
lo, hi = 1e-6, math.pi
for _ in range(200):
    mid = 0.5 * (lo + hi)
    if ph_velocity_ratio(mid) > 0.99:
        lo = mid
    else:
        hi = mid
E_1pct = 0.5 * (lo + hi) * E_a
out["constants"]["E_1pct_MeV"] = E_1pct
verdict("1% 偏离的能量门槛", f"v_ph/c = 0.99 时 E = {E_1pct:.4f} MeV")

# 动量上限与 LHC：7 TeV 质子
LHC_MeV = 7.0e6
ratio_lhc = LHC_MeV / p_max_axis
out["constants"]["lhc_over_pmax"] = ratio_lhc
verdict("动量上限与 7 TeV 质子",
        f"7 TeV / {p_max_axis:.3f} MeV = {ratio_lhc:.3e}（物理 a 下该动量不存在于第一布里渊区）")

# (ii) G：热核桥 G = 12π a² c³ / ħ（Zb017 §7）
G_pred = 12.0 * math.pi * (a_m ** 2) * (C_LIGHT ** 3) / HBAR
ratio_G = G_pred / G_OBS
a_G = math.sqrt(G_OBS * HBAR / (12.0 * math.pi * C_LIGHT ** 3))
out["constants"].update(G_pred=G_pred, G_over_Gobs=ratio_G,
                        a_G_m=a_G, a_G_over_lP=a_G / L_PLANCK)
crit("热核桥复算到 Zb017 §7 的 1.078e46", abs(ratio_G / 1.078e46 - 1) < 0.01,
     f"G_pred = {G_pred:.4e}；G_pred/G_obs = {ratio_G:.3e}")
crit("要 G_pred = G_obs 需 a = 0.163 l_P", abs(a_G / L_PLANCK - 0.163) < 0.002,
     f"a_G = {a_G:.4e} m = {a_G / L_PLANCK:.4f} l_P")
verdict("引力常数", f"物理 a 给 G 偏大 {ratio_G:.3e} 倍；反之 a_G = {a_G/L_PLANCK:.3f} l_P")

# (iii) 面积律计数：ℓ = 1.665 l_P（Zb122 §?）
ell = 1.665 * L_PLANCK
out["constants"].update(a_over_lP=a_m / L_PLANCK, a_over_ell=a_m / ell,
                        ell_over_lP=ell / L_PLANCK)
verdict("面积律计数",
        f"a/l_P = {a_m/L_PLANCK:.3e}；a/ℓ = {a_m/ell:.3e}（ℓ = 1.665 l_P）")

# ---------------------------------------------- §4 与 Zb010/Zb161 的复算
# 独立复核（第二条路径，只用 l_P 的定义 l_P² = ħG/c³）：
#   G_pred = 12π a²c³/ħ = 12π G_obs (a/l_P)²
G_pred_alt = 12.0 * math.pi * G_OBS * (a_m / L_PLANCK) ** 2
crit("热核桥的独立路径（12π G_obs (a/l_P)²）", abs(G_pred_alt / G_pred - 1) < 1e-6,
     f"{G_pred_alt:.4e} 对 {G_pred:.4e}")

# 独立复核：v_ph/c 的四项级数 1 - x²/24 + x⁴/1920（不发散，无相消）
series_1MeV = 1 - x_photon ** 2 / 24 + x_photon ** 4 / 1920
crit("1 MeV 相速度的级数复核", abs(series_1MeV - ratio_1MeV) < 2e-3,
     f"级数 {series_1MeV:.6f} 对闭式 {ratio_1MeV:.6f}")

# 独立复核：a 的另一条写法（c_a' = 434.7536×784.5，直接以 v 为单位）
a_alt = (PURE * 784.5) * HBARC / V_EW
crit("a 的另一条写法（以 v 为单位）", abs(a_alt - a_fm) < 1e-9,
     f"{a_alt:.6f} fm 对 {a_fm:.6f} fm")

# Taylor：f = x⁴ 时，(D_a f - f'')/a² 恒为 2 = (1/12)·24
# 用 Fraction 做精确算术：a 小到 1e-3 时浮点差分会被相消吃掉（实测误差 1e-3）。
from fractions import Fraction

for a_frac in (Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)):
    errs = []
    for x in (Fraction(1), Fraction(2), Fraction(3)):
        D = ((x + a_frac) ** 4 - 2 * x ** 4 + (x - a_frac) ** 4) / (a_frac * a_frac)
        errs.append(abs(D - 12 * x * x) / (a_frac * a_frac))
    crit(f"Zb010 定理 1.2 系数（a={a_frac}）", all(e == 2 for e in errs),
         f"(D_a f - f'')/a² = {float(max(errs)):.10f}（预测 2 = 24/12，精确算术）")

# ξ m_gap = ħc（Zb161 命题 2.1，取 κ=1）
lam1 = 0.37
xi = a_fm / math.sqrt(lam1)
m_gap = E_a * math.sqrt(lam1)
prod = xi * m_gap
crit("ξ m_gap = ħc（κ=1）", abs(prod - HBARC) < 1e-9,
     f"ξ = {xi:.4f} fm；m_gap = {m_gap:.6f} MeV；乘积 = {prod:.6f} MeV·fm")

# ---------------------------------------------------------------- 汇总
n_pass = sum(1 for c in out["criteria"] if c["pass"])
n_fail = len(out["criteria"]) - n_pass
print(f"\n判据组：PASS {n_pass} / {len(out['criteria'])}；FAIL {n_fail}")
print(f"判定组：{len(out['verdicts'])} 条（预期形态不成立＝本篇要报的判定）")

out["summary"] = {"criteria_pass": n_pass, "criteria_total": len(out["criteria"]),
                  "verdicts": len(out["verdicts"])}

dst = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "results", "zb162_scale_ledger.json")
os.makedirs(os.path.dirname(dst), exist_ok=True)
with open(dst, "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print(f"写出 {dst}")
raise SystemExit(0 if n_fail == 0 else 1)
