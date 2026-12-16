"""Zb186 激光的闭合：记录差分作增益源、阈值与三档工程算例

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
四组：
  A 线型：洛伦兹（Zb096 定理 7.2）与多普勒高斯（He-Ne 的非均匀展宽，库外框架）。
  B f→σ 桥：经典振子 σ_peak = 2 r_e f / Δν（r_e = e²/mc），把 Zc039 的振子强度接到截面。
  C 增益符号：Zb096 定理 7.1 的 P_abs = γ f²|U|²；γ<0 给负吸收（场被放大）。
  D 三档工程：He-Ne（气体，增益-损耗）、Nd:YAG（四能级，光泵浦）、红宝石（三能级，光泵浦）。
"""

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb186_laser_closure.json")

C = 2.99792458e8
H = 6.62607015e-34
RE = 2.8179403262e-15  # m, classical electron radius e²/(4π ε0 m c²)


# ---------------------------------------------------------------- A 线型
def lorentz(nu, nu0, dnu):
    return (dnu / (2.0 * math.pi)) / ((nu - nu0) ** 2 + (dnu / 2.0) ** 2)


def gauss(nu, nu0, dnu):
    k = 4.0 * math.log(2.0)
    return math.sqrt(k / math.pi) / dnu * math.exp(-k * (nu - nu0) ** 2 / dnu ** 2)


def line_shape_test():
    nu0, dnu = 4.738e14, 1.5e9  # He-Ne: 632.8 nm, 1.5 GHz
    lo = np.linspace(nu0 - 200 * dnu, nu0 + 200 * dnu, 40001)
    L = np.array([lorentz(x, nu0, dnu) for x in lo])
    G = np.array([gauss(x, nu0, dnu) for x in lo])
    trapz = getattr(np, "trapezoid", None) or np.trapz
    return {
        "nu0": nu0,
        "dnu": dnu,
        "lorentz_peak": float(lorentz(nu0, nu0, dnu)),
        "gauss_peak": float(gauss(nu0, nu0, dnu)),
        "lorentz_integral": float(trapz(L, lo)),
        "gauss_integral": float(trapz(G, lo)),
        "lorentz_fwhm_by_definition": dnu,
        "peak_ratio": float(lorentz(nu0, nu0, dnu) / gauss(nu0, nu0, dnu)),
    }


# ---------------------------------------------------------------- B f→σ 桥
def sigma_peak_from_A(A, lam, n, dnu):
    """σ_peak = A λ² / (4π² n² Δν)（SI；均匀线型 g(0)=2/(πΔν)）。"""
    return A * lam * lam / (4.0 * math.pi ** 2 * n * n * dnu)


def A_from_sigma(sigma, lam, n, dnu):
    return sigma * 4.0 * math.pi ** 2 * n * n * dnu / (lam * lam)


def bridge_table():
    rows = []
    # 标定：氢 Lyman-α（A=6.25e8 s^-1，λ=121.6 nm，Δν=1 GHz 假设）
    rows.append({"name": "H Lyman-α", "A": 6.25e8, "lam_nm": 121.6, "n": 1.0,
                 "dnu": 1e9, "sigma_peak": sigma_peak_from_A(6.25e8, 121.6e-9, 1.0, 1e9),
                 "source": "A=外部已知；λ 见 Zb036"})
    # 晶体：从 σ 反算 A（C）
    rows.append({"name": "Nd:YAG 1064 nm", "sigma": 2.8e-23, "lam_nm": 1064, "n": 1.82,
                 "dnu": 120e9,
                 "A_back": A_from_sigma(2.8e-23, 1064e-9, 1.82, 120e9),
                 "source": "σ=C（厂商表）；Δν 假设"})
    rows.append({"name": "ruby 694.3 nm", "sigma": 2.5e-24, "lam_nm": 694.3, "n": 1.76,
                 "dnu": 330e9,
                 "A_back": A_from_sigma(2.5e-24, 694.3e-9, 1.76, 330e9),
                 "source": "σ=C（Verdeyen 表）；Δν 假设"})
    return rows


# ---------------------------------------------------------------- C 增益符号
def gain_sign():
    """P_abs = γ f² |U|²：γ 的符号直接给吸收/放大。单模 |U|² = g²/((f0²-f²)²+4γ²f²)。"""
    f0, f, g = 1.0, 0.9, 1.0
    out = {}
    for gamma in (0.05, 0.0, -0.05):
        U2 = g * g / ((f0 * f0 - f * f) ** 2 + (2.0 * gamma * f) ** 2)
        P = gamma * f * f * U2
        out[str(gamma)] = {"gamma": gamma, "U2": U2, "P_abs": P}
    return out


# ---------------------------------------------------------------- D 三档工程
def device(name, lam_L, sigma, tau, n, l, R1, R2, alpha, lam_p, eta_p, A,
           mode="four", Ntot=None, Is=None, g0=None, Pp=None):
    g_th = alpha + math.log(1.0 / (R1 * R2)) / (2.0 * l)  # 1/m
    dN_th = g_th / sigma                                   # 1/m³
    V = A * l                                              # m³
    Ep = H * C / lam_p                                     # J
    T = 1.0 - R2                                           # 输出镜透射
    if mode == "four":
        P_th = Ep * dN_th * V / (tau * eta_p)
    else:  # 三能级：泵浦要把一半粒子搬上去，ΔN≈N_tot/2
        P_th = Ep * (Ntot / 2.0) * V / (tau * eta_p)
    eta_s = eta_p * (lam_p / lam_L) * T / (T + 2.0 * alpha * l)
    P_out = None
    if Pp is not None:
        P_out = eta_s * (Pp - P_th)
    return {
        "name": name, "lam_L_nm": lam_L * 1e9, "sigma_m2": sigma,
        "g_th_per_m": g_th, "g_th_per_cm": g_th / 100.0,
        "dN_th_per_m3": dN_th, "dN_th_per_cm3": dN_th / 1e6,
        "V_m3": V, "P_th_W": P_th, "eta_s": eta_s, "P_out_W": P_out,
        "T": T, "g0_per_m": g0, "Is_W_m2": Is,
    }


def engineering():
    rows = []
    # He-Ne：气体，放电泵浦（泵浦功率不作光泵浦算）；给阈值增益与输出
    rows.append(device("He-Ne 632.8 nm", 632.8e-9, 3.0e-17, 1e-7, 1.0,
                       0.30, 1.0, 0.99, 0.02, 632.8e-9, 1.0, 3.14e-6,
                       mode="four", g0=0.10, Is=1.0e5))
    # Nd:YAG：四能级，808 nm 泵浦
    rows.append(device("Nd:YAG 1064 nm", 1064e-9, 2.8e-23, 230e-6, 1.82,
                       0.05, 1.0, 0.90, 0.30, 808e-9, 0.5, 1.0e-5,
                       mode="four", Pp=100.0))
    # 红宝石：三能级，550 nm 泵浦
    rows.append(device("ruby 694.3 nm", 694.3e-9, 2.5e-24, 3e-3, 1.76,
                       0.05, 1.0, 0.90, 0.20, 550e-9, 0.7, 1.0e-5,
                       mode="three", Ntot=1.6e25))
    # He-Ne 输出：P_out = A Is (T/2) (g0/g_th - 1)
    he = rows[0]
    A = 3.14e-6
    he["P_out_W"] = A * he["Is_W_m2"] * (he["T"] / 2.0) * (he["g0_per_m"] / he["g_th_per_m"] - 1.0)
    return rows


def cavity_modes():
    L = 0.30
    fsr = C / (2.0 * L)
    return {"L_m": L, "FSR_Hz": fsr, "gain_bandwidth_Hz": 1.5e9,
            "n_modes_in_band": int(1.5e9 / fsr) + 1}


def main():
    res = {
        "A_lineshape": line_shape_test(),
        "B_bridge": bridge_table(),
        "C_gain_sign": gain_sign(),
        "D_devices": engineering(),
        "D_cavity": cavity_modes(),
    }

    checks = []
    a = res["A_lineshape"]
    checks.append(("A 洛伦兹与高斯各自归一（∫g dν=1）",
                   abs(a["lorentz_integral"] - 1.0) < 2e-3 and abs(a["gauss_integral"] - 1.0) < 2e-3,
                   [a["lorentz_integral"], a["gauss_integral"]]))
    checks.append(("A 等 FWHM 下洛伦兹峰低于高斯（长尾换峰高）",
                   a["peak_ratio"] < 1.0, [a["peak_ratio"]]))
    c = res["C_gain_sign"]
    checks.append(("C γ>0 吸收、γ<0 放大（P_abs 变号）",
                   c["0.05"]["P_abs"] > 0 and c["-0.05"]["P_abs"] < 0,
                   [c["0.05"]["P_abs"], c["-0.05"]["P_abs"]]))
    d = res["D_devices"]
    checks.append(("D Nd:YAG 阈值在 10–200 W（大模体积）",
                   10.0 < d[1]["P_th_W"] < 200.0, [d[1]["P_th_W"]]))
    checks.append(("D 红宝石阈值高于 Nd:YAG 一个量级",
                   d[2]["P_th_W"] / d[1]["P_th_W"] > 5.0, [d[2]["P_th_W"] / d[1]["P_th_W"]]))
    checks.append(("D He-Ne 净增益为正（g0>g_th）",
                   d[0]["g0_per_m"] > d[0]["g_th_per_m"], [d[0]["g0_per_m"], d[0]["g_th_per_m"]]))
    checks.append(("D He-Ne 输出在 0.1–10 mW",
                   1e-4 < d[0]["P_out_W"] < 1e-2, [d[0]["P_out_W"]]))
    checks.append(("D Nd:YAG 斜率效率在 20–60%",
                   0.2 < d[1]["eta_s"] < 0.6, [d[1]["eta_s"]]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)

    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    for r in d:
        print(r["name"], "g_th=%.4f/cm" % r["g_th_per_cm"],
              "dN_th=%.3e/cm3" % r["dN_th_per_cm3"],
              "P_th=%.3e W" % r["P_th_W"],
              "eta_s=%.3f" % r["eta_s"],
              "P_out=%s" % r["P_out_W"])
    print("saved", OUT)


if __name__ == "__main__":
    main()
