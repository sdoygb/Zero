"""Zb197 sigma 的 20 倍口径：分支比、线宽与振子强度的可推性判定

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A 20 倍复算：A_J/A_sigma；
B 口径因子：P/R 两支 x Voigt/Doppler，看残余；
C 对 Zb196 的影响：两种 sigma 口径下的增益；
D 振子强度可推性：Zc039 命题 4.2 的覆盖范围。
"""

import glob
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb197_sigma_caliber.json")

LAM = 1.0566e-5          # m
DNU = 61.25e6            # Hz
A_BAND = 0.34            # s^-1
F_J = 0.03211
SIGMA_EXP = 2.5e-19      # cm^2
DNU_VOIGT = 97.42e6      # Hz
DNU_DOPPLER = 61.25e6


def sigma_from_A(A):
    return A * LAM ** 2 / (4.0 * math.pi ** 2 * DNU) * 1e4  # cm^2


def A_from_sigma(sig_cm2):
    return sig_cm2 * 1e-4 * 4.0 * math.pi ** 2 * DNU / LAM ** 2


def main():
    A_J = A_BAND * F_J
    sig_AJ = sigma_from_A(A_J)
    A_sig = A_from_sigma(SIGMA_EXP)
    ratio = A_J / A_sig
    # B：口径因子
    f_branch = 2.0
    f_width = DNU_VOIGT / DNU_DOPPLER
    factor = f_branch * f_width
    residual = ratio / factor
    # C：Zb196 的增益
    g_exp = 8.887e-7          # 用 sigma_exp
    g_AJ = g_exp * (sig_AJ / SIGMA_EXP)
    g0 = 5e-3
    # D：Zc039 命题 4.2 的覆盖
    hits = glob.glob(os.path.join(ROOT, "Zc039_*.md"))
    hydrogen = False
    if hits:
        txt = open(hits[0], encoding="utf-8").read()
        i = txt.find("命题 4.2")
        seg = txt[i:i + 1500] if i >= 0 else ""
        hydrogen = ("氢" in seg) or ("hydrogen" in seg.lower())

    res = {"A": {"A_J": A_J, "A_sigma": A_sig, "ratio": ratio,
                 "sigma_AJ_cm2": sig_AJ},
           "B": {"f_branch": f_branch, "f_width": f_width, "factor": factor,
                 "residual": residual},
           "C": {"g_sigma_exp": g_exp, "g_sigma_AJ": g_AJ,
                 "ratio_to_g0_exp": g0 / g_exp, "ratio_to_g0_AJ": g0 / g_AJ},
           "D": {"Zc039_4_2_hydrogen_only": hydrogen}}
    checks = []
    checks.append(("A A_J/A_sigma = 20.2 ± 0.5", 19.5 < ratio < 21.0, [ratio]))
    checks.append(("B 口径因子后残余 > 5", residual > 5.0, [residual]))
    checks.append(("C 两口径的增益差 20 倍", 15.0 < sig_AJ / SIGMA_EXP < 25.0,
                   [sig_AJ / SIGMA_EXP]))
    checks.append(("D Zc039 命题 4.2 只覆盖氢（可推性判定成立）", hydrogen, [hydrogen]))
    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("ratio", ratio, "factor", factor, "residual", residual,
          "g_AJ", g_AJ, "g0/g_AJ", g0 / g_AJ)
    print("saved", OUT)


if __name__ == "__main__":
    main()
