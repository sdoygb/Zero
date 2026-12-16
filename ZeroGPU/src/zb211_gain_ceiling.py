"""Zb211 增益的上限（R4）：布居饱和把"缺口 5.6e3"改成 O(1)

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（要报的判定）。
A 分子密度与 Boltzmann 上限 f_J*N；
B 激发率 k = sigma0 * vbar 与泵浦盈额 k n_e tau；
C 由上限反推 sigma 的下界；
D 上限增益与实测 g0 的比；
E 由 sigma 反解 A（与 Delta N 简并）。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb211_gain_ceiling.json")

KB = 1.380649e-23
TORR = 133.322368
P = 20 * TORR
T = 400.0
B_CM = 0.39027610642281646
SIG0 = 5.8039223555846175e-21     # m^2（Zb206）
SIG_PEAK = 2.5e-19                 # cm^2（Zb188/201）
G0_CM = 0.5e-2                     # cm^-1（实测 0.5%/cm）
NE_CM3 = 7.92e10
TAU = 0.0791493140934393
VBAR_CM_S = 6.69e7
LAM = 10.566664880207604e-6
DNU = 97.46e6


def fJ(T=T, J=19):
    kT = T / 1.438776877
    return (2 * J + 1) * math.exp(-B_CM * J * (J + 1) / kT) / (kT / B_CM)


def main():
    n_m3 = P / (KB * T)
    N_cm3 = n_m3 / 1e6
    f_all = fJ(T)
    kT = T / 1.438776877
    Q_odd = sum((2 * j + 1) * math.exp(-B_CM * j * (j + 1) / kT) for j in range(1, 200, 2))
    f_res = (2 * 19 + 1) * math.exp(-B_CM * 19 * 20 / kT) / Q_odd

    res = {"N_cm3": N_cm3, "f_J_all": f_all, "f_J_res": f_res}
    dn_all = f_all * N_cm3
    dn_res = f_res * N_cm3
    res["dn_all"] = dn_all
    res["dn_res"] = dn_res
    res["gmax_all"] = SIG_PEAK * dn_all        # cm^-1
    res["gmax_res"] = SIG_PEAK * dn_res

    # B 激发率与泵浦盈额
    k_cm3s = SIG0 * 1e4 * VBAR_CM_S            # cm^3/s
    excess = k_cm3s * NE_CM3 * TAU
    res["k_cm3s"] = k_cm3s
    res["excess"] = excess

    # C sigma 下界
    sig_min = G0_CM / dn_all
    res["sig_min_cm2"] = sig_min

    # D 比值
    res["ratio_all"] = G0_CM / res["gmax_all"]
    res["ratio_res"] = G0_CM / res["gmax_res"]

    # E A 与简并
    A = 4 * math.pi ** 2 * DNU * SIG_PEAK * 1e-4 / LAM ** 2
    res["A"] = A

    checks = []
    checks.append(("A gmax(f_J 全) 在 0.3–0.6 %/cm", 3e-3 < res["gmax_all"] < 6e-3,
                   [res["gmax_all"]]))
    checks.append(("A gmax(f_J 限制) 在 0.6–1.0 %/cm", 6e-3 < res["gmax_res"] < 1.0e-2,
                   [res["gmax_res"]]))
    checks.append(("B 泵浦盈额 10–100", 10 < excess < 100, [excess]))
    checks.append(("C sigma 下界 2–5e-19 cm^2", 2e-19 < sig_min < 5e-19, [sig_min]))
    checks.append(("D 实测/上限 0.5–2", 0.5 < res["ratio_all"] < 2.0, [res["ratio_all"]]))
    checks.append(("E A 在 5e-4–2e-3 s^-1", 5e-4 < A < 2e-3, [A]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("N", N_cm3, "dn_all", dn_all, "gmax", res["gmax_all"], "ratio", res["ratio_all"])
    print("k", k_cm3s, "excess", excess, "sig_min", sig_min)
    print("saved", OUT)


if __name__ == "__main__":
    main()
