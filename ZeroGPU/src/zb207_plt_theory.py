"""Zb207 P_LT 的理论值：Zc042 的排斥程 a0/2 给 Landau-Teller 指数

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A 排斥程 rho = a0/2（Zc042 命题 4.1）→ P_LT、tau；
B 反解工程值 P=1e-5 所需的 rho；
C 增益：g ∝ sigma0 * tau，用 Zb206 的 sigma0 与 A 的 tau 重算缺口；
D f_J 归一化口径 2 倍后的缺口；
E 缺口全归 n_e 所需的电子密度。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb207_plt_theory.json")

A0 = 5.29177210903e-11          # m
RHO = A0 / 2                    # Zc042 命题 4.1：rho ~ a0/2
AMU = 1.66053907e-27
MU = 22 * AMU                   # CO2-CO2 约化质量
HC_EVCM = 1.239841984e-4
NU3_CM = 2349.3
DE = HC_EVCM * NU3_CM * 1.602176634e-19   # J
KB = 1.380649e-23
T = 400.0
HBAR = 1.054571817e-34
H = 6.62607015e-34
NU_COLL = 2.7006e8              # s^-1（Zb205 的碰撞率）
SIG0_USED = 1e-20               # m^2（Zb200 采用值）
SIG0_PRED = 5.8039223555846175e-21
TAU_USED = 3.70e-4              # s（Zb194/200 采用值）
GAP_OLD = 5626.0
NE_USED = 1e10                  # cm^-3


def lt_exponent(rho, T=T):
    """Landau-Teller 指数的量纲组合（SSH 形式）。"""
    inner = (2 * math.pi ** 2 * MU * DE * rho ** 2 / (HBAR * H)) * (DE / (2 * KB * T))
    return 1.5 * inner ** (1.0 / 3.0)


def main():
    res = {}
    x_rho = lt_exponent(RHO)
    P_rho = math.exp(-x_rho)
    tau_rho = 1.0 / (P_rho * NU_COLL)
    res["A_rho"] = {"rho_m": RHO, "rho_A": RHO / 1e-10, "exponent": x_rho,
                    "P_LT": P_rho, "tau_s": tau_rho}

    # B 反解 rho：P=1e-5
    target = -math.log(1e-5)
    lo, hi = 1e-13, 1e-9
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if lt_exponent(mid) < target:
            lo = mid
        else:
            hi = mid
    rho_star = 0.5 * (lo + hi)
    res["B_solve"] = {"rho_star_m": rho_star, "rho_star_A": rho_star / 1e-10,
                      "ratio_to_a0half": rho_star / RHO}

    # C 增益重算：g ∝ sigma0 * tau
    g_ratio = (SIG0_PRED / SIG0_USED) * (tau_rho / TAU_USED)
    gap_new = GAP_OLD / g_ratio
    res["C_gain"] = {"sigma_ratio": SIG0_PRED / SIG0_USED, "tau_ratio": tau_rho / TAU_USED,
                     "g_ratio": g_ratio, "gap_new": gap_new}

    # D f_J 口径 2 倍
    res["D_fJ"] = {"gap_with_fJ2": gap_new / 2.0}

    # E 缺口全归 n_e
    res["E_ne"] = {"ne_need_cm3": NE_USED * gap_new}

    checks = []
    checks.append(("A 排斥程 a0/2 给 P_LT 在 1e-9–1e-7", 1e-9 < P_rho < 1e-7, [P_rho]))
    checks.append(("A tau 在 10–500 ms", 0.01 < tau_rho < 0.5, [tau_rho]))
    checks.append(("B 反解 rho* = 0.56 倍 a0/2（0.4–0.8）", 0.4 < rho_star / RHO < 0.8,
                   [rho_star / RHO, rho_star / 1e-10]))
    checks.append(("C 重算缺口降到 20–100", 20 < gap_new < 100, [gap_new]))
    checks.append(("D f_J 口径 2 倍后缺口 10–50", 10 < gap_new / 2 < 50, [gap_new / 2]))
    checks.append(("E 所需 n_e 在 1e10–1e12", 1e10 < NE_USED * gap_new < 1e12,
                   [NE_USED * gap_new]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("A", x_rho, P_rho, tau_rho)
    print("B rho*", rho_star, rho_star / 1e-10, rho_star / RHO)
    print("C g_ratio", g_ratio, "gap", gap_new)
    print("saved", OUT)


if __name__ == "__main__":
    main()
