#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd052_four_accounts.py — 第一关的四件账：M_eff、曲率、Little–Parks 振幅、实验窗口。

1. M_eff：一维链模型（界面原子 + N 个涂层原子，界面键刚度 k_I，链内键 1）。
   λ ∝ Σ_ν e_ν(1)²/ω_ν²（零点位移 u_0 ∝ 1/√ω），M_eff = λ/λ_最强单模。
   扫描：N、k_I、质量无序。
2. 曲率：Tolman、Gibbs–Thomson、涂层应变三种修正（meV/原子）。
3. Little–Parks：ΔT_c/T_c ≈ (ξ/R)²（GL，一维环），并检查 R>ξ 的一维条件。
4. 实验窗口：把 M_eff 与 Zd029 的 T_c(M_eff) 表接起来，给第一关的涂层厚度与骨架尺寸。

输出 `ZeroGPU/results/zd052_four_accounts.json`。
FAIL = 本篇要报的判定（某条件下第一关不可达），不是脚本错误。
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd052_four_accounts.json")

KB = 1.380649e-23
HBAR = 1.054571817e-34
EV = 1.602176634e-19
NM = 1e-9
ANG3 = 1e-30  # m^3 per Å^3


# ---------------------------------------------------------------- 1. M_eff

def chain_meff(n_layers: int, k_if: float = 1.0, disorder: float = 0.0,
               seed: int = 1, two_sided: bool = False) -> float:
    """一维链：n 个涂层原子，界面键 k_if（对固定重金属），链内键 1。

    λ/λ_单模 = [Σ_ν e_ν(1)²/ω_ν²] / max_ν[e_ν(1)²/ω_ν²]。
    """
    rng = np.random.default_rng(seed)
    m = 1.0 + disorder * rng.standard_normal(n_layers)
    m = np.clip(m, 0.2, None)
    k = np.zeros((n_layers, n_layers))
    for i in range(n_layers):
        k[i, i] = 2.0
        if i > 0:
            k[i, i - 1] = -1.0
            k[i - 1, i] = -1.0
    if two_sided:
        k[0, 0] += k_if
        k[-1, -1] += k_if
    else:
        k[0, 0] += k_if
    k = k * np.outer(1.0 / np.sqrt(m), 1.0 / np.sqrt(m))
    w2, e = np.linalg.eigh(k)
    w2 = np.clip(w2, 1e-12, None)
    w = e[0, :] ** 2 / w2
    return float(w.sum() / w.max())


def meff_scans() -> dict:
    out = {}
    out["N"] = {str(n): round(chain_meff(n), 2) for n in [2, 4, 6, 8, 10, 12, 16, 20]}
    out["k_if"] = {str(k): round(chain_meff(12, k), 2)
                   for k in [0.1, 0.2, 0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0]}
    dis = {}
    for d in [0.0, 0.02, 0.05, 0.10, 0.20]:
        vals = [chain_meff(12, 1.0, d, s) for s in range(200)]
        dis[str(d)] = [round(float(np.mean(vals)), 2), round(float(np.std(vals)), 2)]
    out["disorder_N12"] = dis
    # 设计格：N=16 与 N=12 在不同无序下的 M_eff
    out["design"] = {}
    for n in [8, 12, 16]:
        row = {}
        for d in [0.0, 0.02, 0.05, 0.10]:
            vals = [chain_meff(n, 1.0, d, s) for s in range(200)]
            row[str(d)] = round(float(np.mean(vals)), 2)
        out["design"][str(n)] = row
    return out


# ---------------------------------------------------------------- 2. 曲率

def curvature() -> dict:
    """R=20/50/100 nm 的三种曲率修正（每原子，meV）。"""
    gamma = 1.0      # J/m^2，界面能的量级（C）
    omega = 1.0e-29  # m^3，原子体积（C）
    delta = 0.3e-9   # m，Tolman 长度（C）
    E_mod = 200e9    # Pa，弹性模量的量级（C）
    rows = []
    for r_nm in [20.0, 50.0, 100.0]:
        r = r_nm * NM
        tolman = 2.0 * delta / r
        gibbs = 2.0 * gamma * omega / r / EV * 1e3  # meV
        for t_nm in [3.0, 5.0, 10.0]:
            eps = t_nm * NM / (2.0 * r)   # 平均应变（内表面 0、外表面 t/R）
            strain = 0.5 * E_mod * eps ** 2 * omega / EV * 1e3  # meV
            rows.append({"R_nm": r_nm, "t_nm": t_nm,
                         "tolman_rel": round(tolman, 4),
                         "gibbs_meV": round(gibbs, 2),
                         "strain_meV": round(strain, 2),
                         "total_meV": round(gibbs + strain, 2)})
    return {"rows": rows, "note": "曲率修正 = Gibbs–Thomson + 应变；Tolman 是相对修正"}


# ---------------------------------------------------------------- 3. Little–Parks

def little_parks() -> dict:
    """ΔT_c/T_c ≈ (ξ/R)²；并给一维条件 R>ξ、线宽 r_w<ξ。"""
    xi = {20.0: [31.8, 91.8], 50.0: [12.7, 36.7]}  # nm，Zd028 的 v_F 两端
    rows = []
    for tc, (xi_lo, xi_hi) in xi.items():
        for r_nm in [50.0, 100.0, 300.0]:
            lo = (xi_lo / r_nm) ** 2
            hi = (xi_hi / r_nm) ** 2
            rows.append({"T_c_K": tc, "R_nm": r_nm,
                         "dTc_over_Tc": [round(lo, 4), round(hi, 4)],
                         "dTc_K": [round(lo * tc, 1), round(hi * tc, 1)],
                         "one_dim_ok": r_nm > xi_hi})
    return {"rows": rows, "note": "R>ξ 才在一维 Little–Parks 区；R<ξ 时公式失效"}


# ---------------------------------------------------------------- 4. 实验窗口

TC_TABLE = [(1, 0.0), (2, 0.0), (3, 0.0), (4, 1.0), (6, 8.9), (8, 32.3),
            (10, 65.0), (12, 101.0), (18, 204.0), (24, 288.0)]


def tc_of_meff(meff: float) -> float:
    """Zd029 §4.3 表的线性插值（T_c^full，Ag/GO 标定）。"""
    if meff <= TC_TABLE[0][0]:
        return TC_TABLE[0][1]
    for (m0, t0), (m1, t1) in zip(TC_TABLE, TC_TABLE[1:]):
        if m0 <= meff <= m1:
            return t0 + (t1 - t0) * (meff - m0) / (m1 - m0)
    return TC_TABLE[-1][1]


def design() -> dict:
    rows = []
    for n in [8, 12, 16]:
        for d in [0.0, 0.05]:
            meff = np.mean([chain_meff(n, 1.0, d, s) for s in range(200)])
            rows.append({"N_layers": n, "t_nm": round(n * 0.25, 1),
                         "disorder": d, "M_eff": round(float(meff), 2),
                         "lambda": round(0.0600 * meff, 3),
                         "Tc_full_K": round(tc_of_meff(meff), 1)})
    # Little–Parks 的骨架尺寸：金刚石骨架 R_eff=0.4135 a，R=2ξ
    lp = []
    for tc, xi in [(20.0, 31.8), (20.0, 91.8), (50.0, 12.7), (50.0, 36.7)]:
        r_nm = 2.0 * xi
        a_nm = r_nm / 0.4135
        lp.append({"T_c_K": tc, "xi_nm": xi, "R_eff_nm": round(r_nm, 1),
                   "diamond_a_nm": round(a_nm, 0)})
    return {"meff_table": rows, "little_parks_scaffold": lp}


def main() -> None:
    payload = {
        "meff": meff_scans(),
        "curvature": curvature(),
        "little_parks": little_parks(),
        "design": design(),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2)

    print("=" * 70)
    print("M_eff(N):", payload["meff"]["N"])
    print("M_eff(k_if, N=12):", payload["meff"]["k_if"])
    print("M_eff(disorder, N=12):", payload["meff"]["disorder_N12"])
    print("-" * 70)
    print("design (N, t, disorder -> M_eff, lambda, Tc):")
    for r in payload["design"]["meff_table"]:
        print("  N=%2d t=%.1f nm d=%.2f  M_eff=%.2f  lam=%.2f  Tc=%.0f K"
              % (r["N_layers"], r["t_nm"], r["disorder"], r["M_eff"], r["lambda"], r["Tc_full_K"]))
    print("-" * 70)
    print("curvature (R, t, Gibbs, strain, total meV):")
    for r in payload["curvature"]["rows"]:
        if r["t_nm"] == 5.0:
            print("  R=%3.0f t=%.0f  Gibbs=%.1f  strain=%.1f  total=%.1f"
                  % (r["R_nm"], r["t_nm"], r["gibbs_meV"], r["strain_meV"], r["total_meV"]))
    print("-" * 70)
    print("Little-Parks (Tc, R, dTc/Tc, dTc):")
    for r in payload["little_parks"]["rows"]:
        print("  T=%2.0f R=%3.0f  dTc/Tc=%s  dTc=%s  R>xi:%s"
              % (r["T_c_K"], r["R_nm"], r["dTc_over_Tc"], r["dTc_K"], r["one_dim_ok"]))
    print("-" * 70)
    print("LP scaffold (diamond):")
    for r in payload["design"]["little_parks_scaffold"]:
        print("  T=%2.0f xi=%.1f  R=%.1f  a=%.0f nm"
              % (r["T_c_K"], r["xi_nm"], r["R_eff_nm"], r["diamond_a_nm"]))
    print("saved:", OUT)


if __name__ == "__main__":
    main()
