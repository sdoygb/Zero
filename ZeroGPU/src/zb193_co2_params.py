"""Zb193 CO2 物性参数的 Zero 链

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A 转动常数 B：Zc040 命题 3.1，输入为键长与原子质量；
B 振动频率：Zb108 格点谐振子，输入为力常数；
C 截面链：Zc039 振子强度 -> A -> sigma，检验口径差；
D 寿命：1/A 与碰撞宽给的时间尺度；
E 碰撞截面：由线宽反推，检验与动力学截面的差；
F 模式填充：几何。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb193_co2_params.json")

C = 2.99792458e8
H = 6.62607015e-34
HBAR = 1.054571817e-34
KB = 1.380649e-23
AMU = 1.66053906660e-27
CM = 100.0  # m^-1 per cm^-1 的换算系数：1 cm^-1 = 100 m^-1


def rotor_B():
    """B = hbar/(4 pi c I)；I 用 amu·A^2，B = 16.8576/I。"""
    mO, mC, r = 15.9949, 12.0, 1.162  # Å
    I = 2.0 * mO * r * r  # amu·Å²（线性 O=C=O，绕质心）
    return {"I_amu_A2": I, "B_cm": 16.8576 / I}


def vib_freq():
    """omega = sqrt(k/mu)；由 nu3=2349 cm^-1 反推力常数。"""
    mO, mC = 15.9949, 12.0
    mu = mC * mO / (mC + mO) * AMU
    nu = 2349.0 * CM * C  # Hz（cm^-1 -> m^-1 -> Hz）
    omega = 2.0 * math.pi * nu
    k = mu * omega ** 2
    return {"mu_kg": mu, "nu3_Hz": nu, "omega": omega, "k_N_per_m": k}


def sigma_chain():
    """sigma -> A 与 A_band*f_J 的对照（口径差）。"""
    sigma = 2.5e-19 * 1e-4          # m^2
    dnu = 61.25e6                   # Hz
    lam = 1.0566e-5                 # m
    A_from_sigma = sigma * 4.0 * math.pi ** 2 * dnu / lam ** 2
    A_band = 0.34                   # s^-1（带，文献）
    f_J = 0.03211
    A_J = A_band * f_J
    return {"A_from_sigma": A_from_sigma, "A_J": A_J,
            "ratio": A_from_sigma / A_J, "tau_rad": 1.0 / A_band}


def collision(nu_width=43e6, P_torr=15.0, T=400.0, M=44.0):
    P = P_torr * 133.322
    n = P / (KB * T)
    m = M * AMU
    vbar = math.sqrt(8.0 * KB * T / (math.pi * m))
    gamma = 2.0 * math.pi * nu_width
    sigma_coll = gamma / (n * vbar)  # m^2
    return {"n_m3": n, "vbar_m_s": vbar, "gamma": gamma,
            "sigma_coll_m2": sigma_coll, "sigma_coll_cm2": sigma_coll * 1e4,
            "tau_coll": 1.0 / gamma,
            "kinetic_sigma_cm2": 3.4e-15,
            "ratio_to_kinetic": sigma_coll * 1e4 / 3.4e-15}


def mode_fill(w_mm=1.5, a_mm=1.4):
    return 1.0 - math.exp(-2.0 * (a_mm / w_mm) ** 2)


def main():
    res = {"A_rotor": rotor_B(), "B_vib": vib_freq(), "C_sigma": sigma_chain(),
           "D_collision": collision(), "E_mode": {"eta_mode": mode_fill()}}
    checks = []
    a = res["A_rotor"]
    checks.append(("A 转动常数 B 与文献 0.3902 差 <1%",
                   abs(a["B_cm"] / 0.3902 - 1.0) < 0.01, [a["B_cm"]]))
    b = res["B_vib"]
    checks.append(("B 反推力常数在 1e3–4e3 N/m",
                   1e3 < b["k_N_per_m"] < 4e3, [b["k_N_per_m"]]))
    c = res["C_sigma"]
    checks.append(("C 截面链口径差：A_J/A_sigma 在 10–50 倍",
                   10.0 < 1.0 / c["ratio"] < 50.0, [1.0 / c["ratio"]]))
    d = res["D_collision"]
    checks.append(("D 反推碰撞截面 >1e-14 cm²（与动力学差 >3 倍）",
                   d["sigma_coll_cm2"] > 1e-14 and d["ratio_to_kinetic"] > 3.0,
                   [d["sigma_coll_cm2"], d["ratio_to_kinetic"]]))
    checks.append(("D 碰撞宽给的时间尺度比 1 ms 小 >1e3 倍",
                   d["tau_coll"] < 1e-3 / 1e3, [d["tau_coll"]]))
    checks.append(("E 模式填充几何值 0.7–0.9",
                   0.7 < res["E_mode"]["eta_mode"] < 0.9,
                   [res["E_mode"]["eta_mode"]]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("B", a["B_cm"], "k", b["k_N_per_m"])
    print("A_sigma", c["A_from_sigma"], "A_J", c["A_J"], "ratio", c["ratio"])
    print("sigma_coll", d["sigma_coll_cm2"], "tau_coll", d["tau_coll"])
    print("saved", OUT)


if __name__ == "__main__":
    main()
