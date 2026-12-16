"""Zb213 残差的根源：谱线峰归一化与转动份额两个因子

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（要报的判定）。
A Voigt 峰与 Lorentz 峰的比（同一 FWHM）：增益截面的正确归一化；
B 用 Voigt 峰重算上限，看剩余比；
C 剩余的比由 T 吸收：解出 g(T)=0.5% 的温度。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb213_residual_source.json")

B_CM = 0.39027610642281646
KB = 1.380649e-23
TORR = 133.322368
P = 20 * TORR
SIG_L = 2.5e-19          # cm^2，Lorentz 归一化（Zb201）
G0 = 0.5e-2              # cm^-1


def dnu_D(T):
    # CO2 10P(20)：61.27 MHz at 400 K，∝√T
    return 61.27 * math.sqrt(T / 400.0)


def fJ(T, J=19, restricted=False):
    kT = T / 1.438776877
    if not restricted:
        Q = kT / B_CM
        return (2 * J + 1) * math.exp(-B_CM * J * (J + 1) / kT) / Q
    Q = sum((2 * j + 1) * math.exp(-B_CM * j * (j + 1) / kT) for j in range(1, 300, 2))
    return (2 * J + 1) * math.exp(-B_CM * J * (J + 1) / kT) / Q


def voigt_ratio(T, dnu_L=57.33):
    """Voigt 峰 / (2/(π Δν_V))。"""
    g_fwhm = dnu_D(T)
    sigma = g_fwhm / (2 * math.sqrt(2 * math.log(2)))
    gamma = dnu_L / 2.0
    a = gamma / (sigma * math.sqrt(2))
    H = math.exp(a * a) * math.erfc(a)          # H(a,0)
    peak_v = H / (sigma * math.sqrt(2 * math.pi))
    dnu_V = 0.5346 * dnu_L + math.sqrt(0.2166 * dnu_L ** 2 + g_fwhm ** 2)
    peak_l = 2.0 / (math.pi * dnu_V)
    return peak_v / peak_l, dnu_V


def gmax(T, restricted, sig):
    N_cm3 = (P / (KB * T)) / 1e6
    return sig * fJ(T, restricted=restricted) * N_cm3   # cm^-1


def main():
    r, dnu_V = voigt_ratio(400.0)
    sig_v = SIG_L * r
    res = {"voigt_ratio": r, "dnu_V": dnu_V, "sigma_V_cm2": sig_v}

    g_full = gmax(400.0, False, sig_v)
    g_res = gmax(400.0, True, sig_v)
    res["g_full_400"] = g_full
    res["g_res_400"] = g_res
    res["ratio_full"] = G0 / g_full
    res["ratio_res"] = G0 / g_res

    # C 解 T：g_full(T) = 0.5%/cm
    lo, hi = 200.0, 900.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if gmax(mid, False, sig_v) < G0:
            hi = mid          # g 随 T 增大而减小；g<0.5 则 T 需更低
        else:
            lo = mid
    T_star = 0.5 * (lo + hi)
    res["T_star"] = T_star

    # D 严格上限与混合比口径
    N_pure = (P / (KB * 400.0)) / 1e6
    res["g_rigorous_bound"] = sig_v * N_pure          # cm^-1，Delta N <= N
    res["mixture"] = {}
    for x in (1.0, 0.25, 0.125, 0.10):
        N_mix = N_pure * x
        g_mix = sig_v * fJ(400.0) * N_mix
        res["mixture"][str(x)] = {"N_cm3": N_mix, "g": g_mix, "ratio": G0 / g_mix}

    checks = []
    checks.append(("A Voigt/Lorentz 峰比在 1.1–1.25", 1.1 < r < 1.25, [r]))
    checks.append(("A Δν_V 与 Zb204 的 97.46 差 <0.3%", abs(dnu_V - 97.46) / 97.46 < 0.003,
                   [dnu_V]))
    checks.append(("B 用 Voigt 后剩余比 1.05–1.15", 1.05 < G0 / g_full < 1.15,
                   [G0 / g_full]))
    checks.append(("C 解出的 T 在 350–400 K", 350 < T_star < 400, [T_star]))
    checks.append(("C 在 T* 处复核 g=0.5%", abs(gmax(T_star, False, sig_v) - G0) < 2e-5,
                   [gmax(T_star, False, sig_v)]))
    checks.append(("D 纯 CO2 的严格上限 >= 1%/cm", res["g_rigorous_bound"] > 1e-2,
                   [res["g_rigorous_bound"]]))
    checks.append(("D 1:1:8 混合比把增益压到 0.05–0.06 %/cm",
                   5.0e-4 < res["mixture"]["0.125"]["g"] < 6.0e-4,
                   [res["mixture"]["0.125"]["g"]]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("r", r, "sigV", sig_v, "g_full", g_full, "ratio", G0 / g_full, "T*", T_star)
    print("rigorous", res["g_rigorous_bound"])
    for kk, vv in res["mixture"].items():
        print("mix", kk, vv["g"], vv["ratio"])
    print("saved", OUT)


if __name__ == "__main__":
    main()
