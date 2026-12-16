"""Zb194 六项缺口的补链

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A 键长↔力常数：Badger 规则（C 经验式）；
B 截面口径：峰值/积分的关系，复算 sigma；
C 碰撞截面：Zc042 的 LJ 势 -> 有效碰撞直径；
D 弛豫：碰撞频率 x Landau-Teller 概率；
E 放电：库内有什么、缺什么（判定项，不设 PASS）。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb194_gap_chains.json")

C = 2.99792458e8


def badger(r_A=1.162):
    """Badger: k(dyne/cm) = 1.86e5/(r-Angstrom - 0.68)^3, 1 N/m = 1e3 dyne/cm."""
    k_dyne = 1.86e5 / (r_A - 0.68) ** 3
    return {"k_N_per_m": k_dyne / 1e3, "k_dyne_cm": k_dyne}


def sigma_peak_relation():
    """sigma_int = A lam^2/(8 pi); sigma_peak = sigma_int * 2/(pi dnu)."""
    lam = 1.0566e-5
    dnu = 61.25e6
    A_sigma = 5.415e-4    # 由 sigma=2.5e-19 反推的 A
    A_J = 0.01092         # 带 A x 分支比
    sig_int = A_sigma * lam ** 2 / (8.0 * math.pi)
    sig_peak = sig_int * 2.0 / (math.pi * dnu)
    sig_peak_J = A_J * lam ** 2 / (4.0 * math.pi ** 2 * dnu)
    return {"sigma_int_m2": sig_int, "sigma_peak_m2": sig_peak,
            "sigma_peak_cm2": sig_peak * 1e4,
            "sigma_peak_from_AJ_cm2": sig_peak_J * 1e4,
            "ratio_AJ_over_Asigma": sig_peak_J / sig_peak}


def collision_diameter(sigma_coll_cm2=1.7006e-14):
    sig_m2 = sigma_coll_cm2 * 1e-4
    d = math.sqrt(sig_m2 / math.pi)
    return {"d_eff_A": d * 1e10, "hard_sphere_A": 3.3,
            "ratio": (d * 1e10) / 3.3}


def relaxation(gamma=2.702e8, P=1e-5):
    tau = 1.0 / (gamma * P)
    return {"P_LT": P, "tau_s": tau, "tau_ms": tau * 1e3}


def main():
    res = {"A_badger": badger(), "B_sigma": sigma_peak_relation(),
           "C_collision": collision_diameter(), "D_relax": relaxation(),
           "E_discharge": {"zero_has": "Zc063 双流体（屏蔽/振荡/复合/平衡）",
                           "zero_missing": "电子能量分布 EEDF（Boltzmann 方程 + 电子碰撞截面）"}}
    checks = []
    a = res["A_badger"]
    checks.append(("A Badger 力常数在 1e3–3e3 N/m",
                   1e3 < a["k_N_per_m"] < 3e3, [a["k_N_per_m"]]))
    b = res["B_sigma"]
    checks.append(("B 峰值公式复算 = 2.5e-19 cm²（<1%）",
                   abs(b["sigma_peak_cm2"] / 2.5e-19 - 1.0) < 0.01,
                   [b["sigma_peak_cm2"]]))
    checks.append(("B A_J 与 A_sigma 的峰值截面比 15–25（20 倍检出）",
                   15.0 < b["ratio_AJ_over_Asigma"] < 25.0,
                   [b["ratio_AJ_over_Asigma"]]))
    c = res["C_collision"]
    checks.append(("C 有效碰撞直径 5–9 Å（大于硬球 3.3 Å）",
                   5.0 < c["d_eff_A"] < 9.0, [c["d_eff_A"]]))
    d = res["D_relax"]
    checks.append(("D LT 弛豫（P=1e-5）给 0.1–10 ms",
                   0.1 < d["tau_ms"] < 10.0, [d["tau_ms"]]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("badger k", a["k_N_per_m"], "sigma", b["sigma_peak_cm2"],
          "ratio", b["ratio_AJ_over_Asigma"], "d_eff", c["d_eff_A"],
          "tau_ms", d["tau_ms"])
    print("saved", OUT)


if __name__ == "__main__":
    main()
