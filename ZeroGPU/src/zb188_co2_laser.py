"""Zb188 CO2 激光器的技术特性：振转能级、增益、效率与工程账

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
四组：
  A 谱线：00°1/10°0/02°0 与 P(20) 的波长；
  B 线宽：多普勒、碰撞（1:1:8，15 Torr）与 Voigt；
  C 增益：转动布居、截面、反转密度、饱和强度；
  D 工程：腔阈值、效率分解、功率、调谐。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb188_co2_laser.json")

C = 2.99792458e8
H = 6.62607015e-34
KB = 1.380649e-23
AMU = 1.66053906660e-27

# 能级（cm^-1，文献值 C）
NU_001 = 2349.3
NU_100 = 1388.1
NU_020 = 1285.5
B_ROT = 0.3902  # cm^-1, 00°1 转动常数


def levels():
    band104 = NU_001 - NU_100
    band94 = NU_001 - NU_020
    out = {"band_10_4": band104, "band_9_4": band94,
           "lambda_10_4_um": 1e4 / band104, "lambda_9_4_um": 1e4 / band94}
    # P(20)：J=19，P 支 ν = ν0 - 2 B J
    for name, nu0 in (("P20_10_4", band104), ("P20_9_4", band94)):
        nu = nu0 - 2.0 * B_ROT * 19
        out[name] = {"nu_cm": nu, "lambda_um": 1e4 / nu}
    # 转动布居（400 K，J=19）
    T = 400.0
    kT_cm = KB * T / (H * C) / 100.0  # cm^-1
    Qrot = kT_cm / B_ROT
    E_J = B_ROT * 19 * 20
    f_J = 39.0 * math.exp(-E_J / kT_cm) / Qrot
    out["T_K"] = T
    out["kT_cm"] = kT_cm
    out["Qrot"] = Qrot
    out["f_J19"] = f_J
    return out


def linewidths(T=400.0, M=44.0):
    nu = C / (10.566e-6)
    doppler = 7.16e-7 * nu * math.sqrt(T / M)
    coll15 = 43e6
    coll20 = coll15 * 20.0 / 15.0
    voigt20 = 0.5346 * coll20 + math.sqrt(0.2166 * coll20 ** 2 + doppler ** 2)
    return {"nu_Hz": nu, "doppler_Hz": doppler,
            "coll_15Torr_Hz": coll15, "coll_20Torr_Hz": coll20,
            "voigt_20Torr_Hz": voigt20}


def gain_block():
    sigma = 2.5e-19 * 1e-4  # cm^2 -> m^2
    g0_cm = 0.005           # 0.5 %/cm
    dN = g0_cm * 1e2 / sigma  # m^-3（g 用 m^-1）
    hnu = H * C / (10.566e-6)
    tau = 1e-3
    Is = hnu / (sigma * tau)  # W/m^2
    return {"sigma_m2": sigma, "g0_per_cm": g0_cm,
            "dN_per_m3": dN, "dN_per_cm3": dN / 1e6,
            "hnu_J": hnu, "tau_s": tau, "Is_W_m2": Is, "Is_W_cm2": Is / 1e4}


def engineering():
    l = 1.0          # m，放电管长
    R1, R2 = 1.0, 0.85
    alpha = 0.0005 * 100.0  # 0.05 %/cm -> 1/m
    g_th = alpha + math.log(1.0 / (R1 * R2)) / (2.0 * l)
    eta_q = (NU_001 - NU_100) / NU_001
    eta_d = 0.5      # 放电激发效率（C）
    eta_mode = 0.8   # 模式填充（C）
    eta = eta_q * eta_d * eta_mode
    T = 1.0 - R2
    eta_s = eta * T / (T + 2.0 * alpha * l)
    return {"l_m": l, "R1": R1, "R2": R2, "alpha_per_m": alpha,
            "g_th_per_m": g_th, "g_th_per_cm": g_th / 100.0,
            "eta_q": eta_q, "eta_d": eta_d, "eta_mode": eta_mode,
            "eta_electro_optic": eta, "eta_s": eta_s,
            "P_out_at_500W_electric_W": eta_s * 500.0}


def tuning():
    """P(J)：ν=ν0−2BJ（波长随 J 增大）；R(J)：ν=ν0+2B(J+1)（波长随 J 减小）。"""
    def lam(nu):
        return 1e4 / nu
    b104 = NU_001 - NU_100
    b94 = NU_001 - NU_020
    P104 = [lam(b104 - 2.0 * B_ROT * 56), lam(b104 - 2.0 * B_ROT * 1)]
    R104 = [lam(b104 + 2.0 * B_ROT * 31), lam(b104 + 2.0 * B_ROT * 1)]
    P94 = [lam(b94 - 2.0 * B_ROT * 40), lam(b94 - 2.0 * B_ROT * 1)]
    R94 = [lam(b94 + 2.0 * B_ROT * 31), lam(b94 + 2.0 * B_ROT * 1)]
    total = [min(R94[0], P94[1], R104[1], P104[1]),
             max(R94[1], P94[0], R104[0], P104[0])]
    return {"P104_um": P104, "R104_um": R104,
            "P94_um": P94, "R94_um": R94, "total_um": total}


def main():
    res = {"A_levels": levels(), "B_linewidths": linewidths(),
           "C_gain": gain_block(), "D_engineering": engineering(),
           "E_tuning": tuning()}
    checks = []
    a = res["A_levels"]
    checks.append(("A P(20) 波长 10.55–10.58 μm",
                   10.55 < a["P20_10_4"]["lambda_um"] < 10.58,
                   [a["P20_10_4"]["lambda_um"]]))
    checks.append(("A P(20)（9.4 μm 带）在 9.50–9.56 μm",
                   9.50 < a["P20_9_4"]["lambda_um"] < 9.56,
                   [a["P20_9_4"]["lambda_um"]]))
    checks.append(("A 转动布居 f_J19 在 2.5–4%",
                   0.025 < a["f_J19"] < 0.04, [a["f_J19"]]))
    b = res["B_linewidths"]
    checks.append(("B 多普勒线宽 55–65 MHz",
                   5.5e7 < b["doppler_Hz"] < 6.5e7, [b["doppler_Hz"]]))
    checks.append(("B 碰撞线宽 43 MHz @15 Torr 标到 20 Torr",
                   abs(b["coll_20Torr_Hz"] - 43e6 * 20 / 15) < 1.0,
                   [b["coll_20Torr_Hz"]]))
    c = res["C_gain"]
    checks.append(("C 反转密度在 1e16–3e17 cm^-3",
                   1e16 < c["dN_per_cm3"] < 3e17, [c["dN_per_cm3"]]))
    checks.append(("C 饱和强度 30–150 W/cm²",
                   30.0 < c["Is_W_cm2"] < 150.0, [c["Is_W_cm2"]]))
    d = res["D_engineering"]
    checks.append(("D 阈值增益 < 小信号增益",
                   d["g_th_per_cm"] < c["g0_per_cm"], [d["g_th_per_cm"], c["g0_per_cm"]]))
    checks.append(("D 电光效率 15–20%",
                   0.15 < d["eta_electro_optic"] < 0.20,
                   [d["eta_electro_optic"]]))
    checks.append(("D 500 W 电输入给 40–70 W 输出",
                   40.0 < d["P_out_at_500W_electric_W"] < 70.0,
                   [d["P_out_at_500W_electric_W"]]))
    e = res["E_tuning"]
    checks.append(("E 总调谐覆盖 9.2–10.9 μm",
                   e["total_um"][0] < 9.30 and e["total_um"][1] > 10.80,
                   e["total_um"]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("P20", a["P20_10_4"], "f_J", a["f_J19"])
    print("doppler", b["doppler_Hz"], "voigt20", b["voigt_20Torr_Hz"])
    print("dN", c["dN_per_cm3"], "Is", c["Is_W_cm2"])
    print("eta", d["eta_electro_optic"], "gth", d["g_th_per_cm"], "Pout", d["P_out_at_500W_electric_W"])
    print("tuning", e)
    print("saved", OUT)


if __name__ == "__main__":
    main()
