"""Zb215 反转效率、温度上限与混合比下界：饱和动力学 + 一条增益

口径：PASS ＝ 预期形态成立。
A 饱和动力学给 η = Wτ/(1+Wτ)
B 单支线上限 ΔN ≤ f_J N（对 (N_u,N_l) 扫描验证）
C 由 g0 反解 T_max 与 x_min(T)
D 1:1:8 需要的 σ 倍数
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb215_inversion_theory.json")

B_CM = 0.39027610642281646
KB = 1.380649e-23
TORR = 133.322368
P = 20 * TORR
J = 19
SIG_V = 2.9138e-19        # cm^2，Voigt 峰（400 K 口径，Zb211 §A3）
G0 = 0.5e-2               # cm^-1
K_EXC = 2.99e-9           # cm^3/s（Zb200 命题 4.1）
NE = 6.24e10              # cm^-3（Zb213 §B3）
TAU_LT = 79.1e-3          # s（Zb213 §B2）
TAU_LO = 3.25e-3          # s（Zb213 命题 E3.3 下界）


def fJ(T, J=J):
    kT = T / 1.438776877
    return (2 * J + 1) * math.exp(-B_CM * J * (J + 1) / kT) / (kT / B_CM)


def dnu_D(T):
    return 61.27 * math.sqrt(T / 400.0)


def voigt_peak(T, dnu_L=57.33):
    sigma = dnu_D(T) / (2 * math.sqrt(2 * math.log(2)))
    a = (dnu_L / 2.0) / (sigma * math.sqrt(2))
    return math.exp(a * a) * math.erfc(a) / (sigma * math.sqrt(2 * math.pi))


def g_pure(T):
    """纯 CO2、η=1 的上限（cm^-1）。SIG_V 是 400 K 峰截面，按峰形修正到 T。"""
    N = (P / (KB * T)) / 1e6
    r = voigt_peak(T) / voigt_peak(400.0)
    return SIG_V * r * fJ(T) * N


def main():
    res = {}
    W = K_EXC * NE
    eta_lt = W * TAU_LT / (1 + W * TAU_LT)
    eta_lo = W * TAU_LO / (1 + W * TAU_LO)
    res["W"] = W
    res["eta_lt"] = eta_lt
    res["eta_lo"] = eta_lo

    # B 上限扫描：ΔN = f_u N_u - f_l N_l ≤ f_u N
    worst = 0.0
    T = 400.0
    N = (P / (KB * T)) / 1e6
    fu, fl = fJ(T), fJ(T + 1)
    for i in range(0, 101):
        Nu = N * i / 100.0
        Nl = N * (100 - i) / 100.0
        dN = fu * Nu - fl * Nl
        worst = max(worst, dN / (fu * N))
    res["bound_ratio_max"] = worst

    # C T_max 与 x_min(T)
    Ts = [200, 250, 300, 350, 373, 400, 450, 500]
    tab = {}
    for T in Ts:
        g = g_pure(T)
        tab[str(T)] = {"g_pure": g, "x_min_eta1": G0 / g,
                      "x_min_eta_lt": G0 / (g * eta_lt)}
    res["table"] = tab
    # T_max: g_pure(T)=G0
    lo, hi = 200.0, 600.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if g_pure(mid) > G0:
            lo = mid
        else:
            hi = mid
    res["T_max"] = 0.5 * (lo + hi)

    # D 1:1:8 所需 σ 倍数
    need = {}
    for T in (300, 400):
        g_x = g_pure(T) * 0.125
        need[str(T)] = G0 / (g_x * eta_lt)
    res["sigma_factor_1_1_8"] = need

    checks = [
        ("A W = k n_e 在 150–250 s^-1", 150 < W < 250, [W]),
        ("A η(LT, τ=79.1 ms) 在 0.90–0.97", 0.90 < eta_lt < 0.97, [eta_lt]),
        ("A η(τ=3.25 ms) 在 0.30–0.50", 0.30 < eta_lo < 0.50, [eta_lo]),
        ("B 上限比值 ≤ 1（扫描 101 点）", worst <= 1.0 + 1e-12, [worst]),
        ("C T_max 在 360–380 K", 360 < res["T_max"] < 380, [res["T_max"]]),
        ("C x_min(300 K, η=1) 在 0.65–0.75", 0.65 < tab["300"]["x_min_eta1"] < 0.75,
         [tab["300"]["x_min_eta1"]]),
        ("D 1:1:8 在 300 K 需 σ×5–10", 5 < need["300"] < 10, [need["300"]]),
    ]
    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("W", W, "eta_lt", eta_lt, "eta_lo", eta_lo)
    print("T_max", res["T_max"], "bound", worst)
    for T in Ts:
        print(T, "g_pure=%.4f x_min(eta1)=%.3f x_min(etaLT)=%.3f" %
              (tab[str(T)]["g_pure"], tab[str(T)]["x_min_eta1"],
               tab[str(T)]["x_min_eta_lt"]))
    print("sigma factor", need)
    print("saved", OUT)


if __name__ == "__main__":
    main()
