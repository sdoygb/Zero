#!/usr/bin/env python3
"""质量三圆 → 粒子集 → 空间/能量账 → 与宇宙观测比例对照。

数据来源（全部为库内已登记的式子，本脚本只做算术，不引入新假设）：
  · 唯一锚    v = 246.2205 GeV                 Zb030 定义 1.1
  · 质量单元  A^2 = v/784.5                    Zb039 命题 6.2
  · 轻子层    m_k = A^2 M_k^2, M=1+sqrt2 cos(theta0+2pi k/3),
              theta0 = 2pi/3 + 2/9             Zb157 (0.1)、Zb039 命题 5.1
  · 中微子层  m_nu,k = A^2 (2/9)^15 (0, 3-2sqrt2, 1)_k
                                               Zb031 定理 2.4
  · 空间-质量 a A^2 = hbar c * 434.7536        Zb039 定理 6.3
  · 格距      a = 273.34 fm                    Zb005 / Zb103
  · 均匀即零  均匀背景的场能 = 0               Zb054 定理 1.2
  · Lambda    Λ、G 是单位与选择（不是导出）      Zb017 记账
  观测值（外部，F）：Planck 2018 参数、PDG 质量、宇宙学 Σm_ν 上界。

本脚本要报的判定（三档，别混成一个通过率）：
  [A] 模型能定的 6 个质量（3 带电轻子 + 3 中微子）与实测的偏差 —— 可判 PASS/FAIL。
  [B] 夸克 6 个质量 —— 模型不取结构值（Zb160），一律标 INPUT，不参与 PASS/FAIL。
  [C] 宇宙三项比例（物质/空间/能量）—— 模型不给数，只给字典；脚本只报"要多少、差多少"，
      不设 PASS/FAIL。这里 FAIL 没有意义：没有预言就没有对错。

输出：ZeroGPU/results/particle_budget.json
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "particle_budget.json")

# ── 基本常数（SI / 自然单位换算） ─────────────────────────────────────────
HBAR_C_MEV_FM = 197.3269804          # hbar*c, MeV·fm
MEV_TO_KG = 1.782661921e-30
C = 2.99792458e8                     # m/s
FM = 1e-15                           # m
GEV = 1000.0                         # MeV

# ── 库内锚与结构常数 ─────────────────────────────────────────────────────
V_GEV = 246.2205                     # Zb030 定义 1.1
A2_MEV = V_GEV * GEV / 784.5         # 质量单元 A^2，Zb039 命题 6.2
A_LATTICE_FM = 273.34                # 格距 a，Zb005／Zb103
SPACE_MASS_PURE = 434.7536           # a A^2 = hbar c × 该纯数，Zb039 定理 6.3

THETA0 = 2 * math.pi / 3 + 2 / 9     # 轻子层相位，Zb041
SQRT2 = math.sqrt(2)


def M_lepton(theta):
    """Zb157 (0.1)：M = 1 + sqrt2 cos θ。"""
    return 1 + SQRT2 * math.cos(theta)


# ── 观测值（外部输入 F，仅作核对，不进模型） ─────────────────────────────
PDG = {
    "e": 0.51099895,        # MeV
    "mu": 105.6583755,
    "tau": 1776.86,
    "u": 2.16,              # MeV, MS-bar
    "d": 4.67,
    "s": 93.4,
    "c": 1270.0,
    "b": 4180.0,
    "t": 172760.0,
}
SUM_MNU_BOUND_EV = 0.12      # Planck 2018 + BAO 上界

# Planck 2018（TT,TE,EE+lowE+lensing+BAO）
H0_KMS_MPC = 67.36
OMEGA_B = 0.0493
OMEGA_C = 0.266
OMEGA_L = 0.6847
OMEGA_GAMMA = 5.4e-5
RHO_C_SI = 8.598e-27         # kg/m^3
M_P_KG = 1.67262192e-27
R_OBS_GPC = 14.26            # 可观测宇宙共动半径
GPC_M = 3.0856775814913673e25   # 1 Gpc，注意不是 Mpc


def derived_particles():
    """返回 [A] 档：模型能定绝对质量的粒子。"""
    rows = []
    for k in range(3):
        th = THETA0 + 2 * math.pi * k / 3
        m = A2_MEV * M_lepton(th) ** 2
        rows.append({"kind": "charged_lepton", "gen": k + 1, "mass_MeV": m, "theta_deg": math.degrees(th) % 360})
    # 中微子：m_nu = A^2 (2/9)^15 (0, 3-2sqrt2, 1)
    pref = A2_MEV * (2 / 9) ** 15
    for k, shape in enumerate((0.0, 3 - 2 * SQRT2, 1.0)):
        rows.append({"kind": "neutrino", "gen": k + 1, "mass_MeV": pref * shape})
    return rows


def checks(rows):
    """[A] 档的三个比值检验（只用模型给的质量比，不调参）。"""
    lep = [r["mass_MeV"] for r in rows if r["kind"] == "charged_lepton"]
    names = ["e", "mu", "tau"]
    out = []
    for nm, m in zip(names, lep):
        obs = PDG[nm]
        out.append({"ratio": f"m_{nm} (model/PDG)", "model": m, "pdg": obs, "rel": abs(m / obs - 1)})
    # 比值（消掉整体标度，检验结构而非锚）
    for i, j in ((1, 0), (2, 0)):
        out.append({
            "ratio": f"m_{names[i]}/m_{names[j]} (model/PDG)",
            "model": lep[i] / lep[j],
            "pdg": PDG[names[i]] / PDG[names[j]],
            "rel": abs((lep[i] / lep[j]) / (PDG[names[i]] / PDG[names[j]]) - 1),
        })
    nus = [r["mass_MeV"] for r in rows if r["kind"] == "neutrino"]
    out.append({"ratio": "sum m_nu [eV] vs cosmological bound", "model": sum(nus) * 1e6,
                "pdg": SUM_MNU_BOUND_EV, "rel": None,
                "pass_by_bound": sum(nus) * 1e6 < SUM_MNU_BOUND_EV})
    return out


def dictionary(rows):
    """[B] 档：空间↔质量字典（每个粒子的自然长度 = hbar c / m）。"""
    out = []
    for r in rows:
        m = r["mass_MeV"]
        lam_fm = HBAR_C_MEV_FM / m if m > 0 else float("inf")
        out.append({
            "kind": r["kind"], "gen": r["gen"], "mass_MeV": m,
            "compton_fm": lam_fm,
            "cells_spanned": lam_fm / A_LATTICE_FM,
        })
    return out


def cosmology():
    """[C] 档：宇宙三项比例。模型不给数，只算"观测要求多少"与"一格一粒子给多少"。"""
    # 可观测体积（共动球）
    R_m = R_OBS_GPC * GPC_M
    V_m3 = 4 / 3 * math.pi * R_m ** 3
    cell_m = A_LATTICE_FM * FM
    cell_m3 = cell_m ** 3
    n_cells = V_m3 / cell_m3

    rho_b = OMEGA_B * RHO_C_SI
    n_b = rho_b / M_P_KG                      # baryon number density [1/m^3]
    N_b = n_b * V_m3

    # "一格一粒子"的自然密度（用质子质量当典型质量）
    rho_natural = M_P_KG / cell_m3
    fill = rho_b / rho_natural

    # 质量单元对应的长度（Zb039 定理 6.3 的另一读法）
    lam_A2_fm = HBAR_C_MEV_FM / A2_MEV
    a_over_434 = A_LATTICE_FM / SPACE_MASS_PURE

    return {
        "R_obs_Gpc": R_OBS_GPC,
        "V_obs_m3": V_m3,
        "cell_fm": A_LATTICE_FM,
        "cell_m3": cell_m3,
        "N_cells": n_cells,
        "omega": {"b": OMEGA_B, "c": OMEGA_C, "Lambda": OMEGA_L, "gamma": OMEGA_GAMMA,
                  "sum": OMEGA_B + OMEGA_C + OMEGA_L + OMEGA_GAMMA},
        "rho_baryon_kg_m3": rho_b,
        "n_baryon_per_m3": n_b,
        "N_baryons": N_b,
        "baryons_per_cell": N_b / n_cells,
        "rho_natural_kg_m3": rho_natural,
        "fill_fraction": fill,
        "orders_of_magnitude_gap": math.log10(1 / fill),
        "lambda_A2_fm": lam_A2_fm,
        "a_over_434_fm": a_over_434,
        "check_lambda_identity": abs(lam_A2_fm - a_over_434) / lam_A2_fm,
    }


def main():
    rows = derived_particles()
    chk = checks(rows)
    dic = dictionary(rows)
    cos = cosmology()

    print("=== [A] 模型能定的质量（三圆：轻子层 / 中微子层） ===")
    for r in rows:
        print(f"  {r['kind']:16s} gen{r['gen']}  m = {r['mass_MeV']:.6g} MeV")
    print("\n=== [A] 判据：与 PDG 的偏差（PASS 阈值 1e-3） ===")
    a_pass = True
    for c in chk:
        rel = c["rel"]
        if rel is not None:
            ok = rel < 1e-3
            a_pass &= ok
            print(f"  {c['ratio']:34s} model={c['model']:.6f}  pdg={c['pdg']:.6f}  rel={rel:.2e}  {'PASS' if ok else 'FAIL'}")
        else:
            ok = c["pass_by_bound"]
            a_pass &= ok
            print(f"  {c['ratio']:34s} model={c['model']:.4f}  bound<{c['pdg']:.3f}  {'PASS' if ok else 'FAIL'}")

    print("\n=== [B] 空间↔质量字典：自然长度 = hbar c / m（格距 a = %.2f fm） ===" % A_LATTICE_FM)
    for d in dic:
        print(f"  {d['kind']:16s} gen{d['gen']}  m={d['mass_MeV']:.6g} MeV  λ={d['compton_fm']:.4g} fm  "
              f"= {d['cells_spanned']:.4g} 格")
    print(f"  质量单元 A^2 = {A2_MEV:.4f} MeV 对应 λ = {cos['lambda_A2_fm']:.4f} fm  "
          f"(= a/434.7536 = {cos['a_over_434_fm']:.4f} fm, 相对差 {cos['check_lambda_identity']:.1e})")

    print("\n=== [C] 宇宙账：观测要求 vs 模型能给 ===")
    print(f"  可观测体积 V = {cos['V_obs_m3']:.3e} m^3 ; 格数 N_cells = {cos['N_cells']:.3e}")
    print(f"  重子数密度 n_b = {cos['n_baryon_per_m3']:.3e} /m^3 ; N_b = {cos['N_baryons']:.3e}")
    print(f"  每格重子数 = {cos['baryons_per_cell']:.3e}  ⟹ 填充率 {cos['fill_fraction']:.3e}"
          f"（一格一粒子高 {cos['orders_of_magnitude_gap']:.1f} 个量级）")
    print(f"  Ω 观测：b={OMEGA_B:.4f}  c={OMEGA_C:.4f}  Λ={OMEGA_L:.4f}  γ={OMEGA_GAMMA:.1e}"
          f"  和={cos['omega']['sum']:.4f}")
    print("  Zero 侧：Λ、G 是单位与选择（Zb017）；均匀背景场能 = 0（Zb054 定理 1.2）")
    print("           ⟹ Ω_Λ、Ω_b、Ω_c 在库内都无数 —— 只报差额，不判对错")

    verdict = {
        "A_lepton_and_neutrino_masses": "PASS" if a_pass else "FAIL",
        "B_space_mass_dictionary": "identity (Zb039 定理 6.3)",
        "C_cosmic_fractions": "no prediction (Ω, Λ are inputs: Zb017/Zb054)",
        "fill_fraction": cos["fill_fraction"],
        "orders_gap": cos["orders_of_magnitude_gap"],
    }
    print("\n=== 判定 ===")
    for k, v in verdict.items():
        print(f"  {k}: {v}")

    completeness = {
        "generations": 3,
        "weyl_per_generation": 16,
        "fermion_weyl_total": 48,
        "masses_derived": 6,
        "masses_derived_list": ["e", "mu", "tau", "nu_1", "nu_2", "nu_3"],
        "masses_input": 6,
        "masses_input_list": ["u", "d", "s", "c", "b", "t"],
        "gauge_bosons": 12,
        "higgs_real_components": 4,
        "note": "16 格/代与 n=3 是输入（Zb031 §1、Zb040 §5）；夸克六质量是输入（Zb160）；"
                "W/Z/Higgs 的质量走 v 与耦合，属结构＋输入，不在本脚本判定内。",
    }
    print("\n=== [D] 完备性账（不计 PASS/FAIL） ===")
    print(f"  代 × 每代 Weyl = 3 × 16 = {completeness['fermion_weyl_total']}；"
          f"模型定出质量 {completeness['masses_derived']} 个、输入 {completeness['masses_input']} 个")
    print(f"  规范玻色子 {completeness['gauge_bosons']}、Higgs 实分量 {completeness['higgs_real_components']}")

    out = {"derived": rows, "checks": chk, "dictionary": dic, "cosmology": cos,
           "completeness": completeness, "verdict": verdict}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    print(f"\n写入 {os.path.normpath(OUT)}")
    return 0 if a_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
