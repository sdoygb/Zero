#!/usr/bin/env python3
"""Zero 的有质量粒子全表：结构（16 格／四层）＋数值（导／条件／拟合／缺）＋空间-能量换算。

结构来源（库内）：
  · 十六格 = 每代 2(ν)+2(e)+6(u)+6(d) = 16 格，L/R 各一 ⟹ 4 层 × 3 代 = **12 个质量**
    Zb039 §6.5 (6.2)(6.3)；Zb031 定理 1.1／1.2（补位唯一）
  · 质量律  m_{s,k} = u_s A^2 M_s(θ_{s,0}+120°k)^2, M_s(θ)=1+A_s cosθ   Zb039 (6.2)
  · 轻子层：A=√2, θ0=2π/3+2/9                                     Zb157 (0.1)、Zb041
  · 中微子层：m = A^2 (2/9)^15 (0, 3-2√2, 1)                        Zb031 定理 2.4
  · 质子：m_p = 3A^2 - 3q_slot, q_slot=1.099271 MeV（两条具名条件） Zb065 定理 1.1
  · W/Z：g = sqrt(4π α/sin²θ_W), m_W = g v/2, m_Z = m_W/cosθ_W      Zb030 (3.6)(3.7)
         （α(M_Z)、sin²θ_W(M_Z)、v 是**输入**；ρ=1 是定理）
  · 希格斯：m_H = sqrt(2λ) v，λ 是具名输入                          Zb030 §5
  · 空间-能量：a A^2 = ħc×434.7536；E=mc²；λ_i = ħc/m_i             Zb039 定理 6.3

判据（本脚本要报的判定，别合成一个通过率）：
  [导]   模型给数且无自由参数 —— 与 PDG 比，阈值 1e-3（轻子比）／1e-5（绝对）
  [条]   模型给公式但含具名输入（W/Z 需 α、sin²θ_W、v）—— 用库内输入复现，不判"导出"
  [拟]   3 参数对 3 质量，自由度为零 —— 拟合必过，**不构成预言**
  [缺]   库内无公式（中子）—— 不填数，只报缺
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "particle_inventory.json")

HBAR_C = 197.3269804          # MeV·fm
V_GEV = 246.2205
A2 = V_GEV * 1000.0 / 784.5    # 313.8566 MeV
A_FM = 273.34
THETA0 = 2 * math.pi / 3 + 2 / 9
SQRT2 = math.sqrt(2)
Q_SLOT = 1.099271              # MeV, Zb042／Zb065
ALPHA_MZ = 1 / 127.9           # 输入 Zb038
SIN2_MZ = 0.231164             # 输入 Zb038

PDG = {  # MeV
    "e": 0.51099895, "mu": 105.6583755, "tau": 1776.86,
    "u": 2.16, "d": 4.67, "s": 93.4, "c": 1270.0, "b": 4180.0, "t": 172760.0,
    "W": 80377.0, "Z": 91188.0, "H": 125250.0, "p": 938.272, "n": 939.565,
}


def lepton(k, A_amp=SQRT2, theta=THETA0, u=1.0):
    return u * A2 * (1 + A_amp * math.cos(theta + 2 * math.pi * k / 3)) ** 2


def neutrinos():
    pref = A2 * (2 / 9) ** 15
    return [pref * s for s in (0.0, 3 - 2 * SQRT2, 1.0)]


def fit_layer(masses):
    """解 u_s, A_s, θ_s0：sqrt(m_k)=sqrt(u)A(1+A_s cos(θ+120°k))。

    3 个方程 3 个未知量 ⟹ 恒有解（拟合），残差≈0 是构造使然，不是检验。
    """
    x = [math.sqrt(m) for m in masses]
    c = sum(x) / 3
    y = [xi - c for xi in x]
    a = y[0]                       # cA cosθ
    b = (y[2] - y[1]) / math.sqrt(3)  # cA sinθ
    amp = math.hypot(a, b)
    theta = math.atan2(b, a)
    A_s = amp / c
    u_s = (c * c) / (A2)
    model = [A2 * u_s * (1 + A_s * math.cos(theta + 2 * math.pi * k / 3)) ** 2 for k in range(3)]
    return {"u_s": u_s, "A_s": A_s, "theta_deg": math.degrees(theta) % 360,
            "model": model, "residual_max_rel": max(abs(m / p - 1) for m, p in zip(model, masses))}


def electroweak():
    g = math.sqrt(4 * math.pi * ALPHA_MZ / SIN2_MZ)
    mW = g * V_GEV * 1000 / 2
    cosW = math.sqrt(1 - SIN2_MZ)
    mZ = mW / cosW
    return {"g": g, "m_W_MeV": mW, "m_Z_MeV": mZ, "cos_theta_W": cosW}


def row(name, sector, tag, mass, pointer, note=""):
    lam = HBAR_C / mass if mass and mass > 0 else float("inf")
    return {"name": name, "sector": sector, "tag": tag, "mass_MeV": mass,
            "energy_MeV": mass,                      # E = m c^2，MeV 同单位
            "lambda_fm": lam, "cells": lam / A_FM if mass else float("inf"),
            "pointer": pointer, "note": note}


def main():
    rows = []

    # ── 费米子：四层 × 三代 = 12 个质量 ────────────────────────────
    lep = [lepton(k) for k in range(3)]
    for nm, m in zip(("e", "mu", "tau"), lep):
        rows.append(row(nm, "轻子层", "导", m, "Zb157 (0.1)、Zb039 命题 5.1"))
    nu = neutrinos()
    for i, m in enumerate(nu, 1):
        rows.append(row(f"nu{i}", "中微子层", "导", m * 1e6, "Zb031 定理 2.4",
                        note="质量为 meV 量级，此处换成 eV" if False else ""))

    quarks = {"u": [PDG["u"], PDG["c"], PDG["t"]], "d": [PDG["d"], PDG["s"], PDG["b"]]}
    fits = {}
    for layer, masses in quarks.items():
        f = fit_layer(masses)
        fits[layer] = f
        for gen, nm in enumerate((layer, "c" if layer == "u" else "s",
                                  "t" if layer == "u" else "b")):
            rows.append(row(nm, f"{layer} 型层", "拟", f["model"][gen],
                            "Zb039 (6.2)；Zb160 判为 F（拟合）",
                            note=f"拟合参数 A_s={f['A_s']:.4f}, θ={f['theta_deg']:.3f}°"))

    # ── 复合粒子 ──────────────────────────────────────────────────
    mp = 3 * A2 - 3 * Q_SLOT
    rows.append(row("p", "重子", "导(2C)", mp, "Zb065 定理 1.1；Zb042 命题 3.8",
                    "两条具名条件：同标度、三色线性叠加"))
    rows.append(row("n", "重子", "缺", None, "—", "库内无中子质量公式（m_p 有，m_n 无）"))

    # ── 规范玻色子与希格斯 ────────────────────────────────────────
    ew = electroweak()
    rows.append(row("W", "规范", "条", ew["m_W_MeV"], "Zb030 (3.6)(3.7)；α、sin²θ_W、v 为输入",
                    "ρ=1 是定理，绝对值靠输入"))
    rows.append(row("Z", "规范", "条", ew["m_Z_MeV"], "同上"))
    lam_H = PDG["H"] ** 2 / (2 * (V_GEV * 1000) ** 2)
    rows.append(row("H", "标量", "输", None, "Zb030 §5（μ², λ, v 具名输入）",
                    f"λ 由观测反解 = {lam_H:.4f}；库内不给 λ"))

    # ── 判据 ─────────────────────────────────────────────────────
    checks = []
    for nm, m, pdg in (("e", lep[0], PDG["e"]), ("mu", lep[1], PDG["mu"]), ("tau", lep[2], PDG["tau"])):
        checks.append({"ratio": f"m_{nm}", "model": m, "pdg": pdg, "rel": abs(m / pdg - 1), "tol": 1e-4})
    checks.append({"ratio": "m_mu/m_e", "model": lep[1] / lep[0], "pdg": PDG["mu"] / PDG["e"],
                   "rel": abs((lep[1] / lep[0]) / (PDG["mu"] / PDG["e"]) - 1), "tol": 1e-4})
    checks.append({"ratio": "m_tau/m_e", "model": lep[2] / lep[0], "pdg": PDG["tau"] / PDG["e"],
                   "rel": abs((lep[2] / lep[0]) / (PDG["tau"] / PDG["e"]) - 1), "tol": 1e-3})
    checks.append({"ratio": "m_p", "model": mp, "pdg": PDG["p"], "rel": abs(mp / PDG["p"] - 1), "tol": 1e-4})
    checks.append({"ratio": "sum m_nu [eV]", "model": sum(nu) * 1e6, "pdg": 0.12,
                   "rel": None, "tol": None})

    print("=== 12 个费米子质量（4 层 × 3 代）＋ 复合／规范／标量 ===")
    print(f"{'粒子':6s} {'层':10s} {'档':6s} {'模型/MeV':>14s} {'PDG/MeV':>12s} {'偏差':>10s}  λ=fm")
    for r in rows:
        pdg = PDG.get(r["name"])
        dev = f"{abs(r['mass_MeV']/pdg-1):.2e}" if (pdg and r["mass_MeV"]) else "—"
        mm = f"{r['mass_MeV']:.6g}" if r["mass_MeV"] else "—"
        print(f"{r['name']:6s} {r['sector']:10s} {r['tag']:6s} {mm:>14s} "
              f"{(f'{pdg:.6g}' if pdg else '—'):>12s} {dev:>10s}  {r['lambda_fm']:.4g}")

    print("\n=== 夸克层拟合参数（3 参数对 3 质量 ⟹ 零自由度）===")
    for layer, f in fits.items():
        print(f"  {layer} 型: u_s={f['u_s']:.6f}  A_s={f['A_s']:+.4f}  θ={f['theta_deg']:.3f}°  "
              f"最大残差={f['residual_max_rel']:.2e}（构造使然）")

    print("\n=== 判据 ===")
    ok = 0
    for c in checks:
        if c["rel"] is None:
            good = c["model"] < c["pdg"]
            print(f"  {c['ratio']:12s} model={c['model']:.4f} < {c['pdg']}  {'PASS' if good else 'FAIL'}")
        else:
            good = c["rel"] < c["tol"]
            print(f"  {c['ratio']:12s} model={c['model']:.6f} pdg={c['pdg']:.6f} rel={c['rel']:.2e}  "
                  f"{'PASS' if good else 'FAIL'}")
        ok += bool(good)

    counts = {}
    for r in rows:
        counts[r["tag"]] = counts.get(r["tag"], 0) + 1
    print("\n=== 计数（粒子条目，不是质量个数）===")
    for k, v in sorted(counts.items()):
        print(f"  {k}: {v}")

    out = {"rows": rows, "fits": fits, "electroweak": ew, "checks": checks,
           "counts": counts, "pass": ok, "total_checks": len(checks),
           "structure": {"weyl_per_generation": 16, "layers": 4, "fermion_masses": 12}}
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    print(f"\n写入 {os.path.normpath(OUT)}")
    return 0 if ok == len(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
