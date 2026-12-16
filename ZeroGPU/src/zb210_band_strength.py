"""Zb210 谱线强度（R3）：A_band 与 sigma_peak 是一个自由度

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（要报的判定）。
A 关系式 A = 4 pi^2 n^2 dnu sigma / lambda^2（Zb201 命题 3.1 的反解）；
B 两个 sigma 口径各给一个 A，看它是否落在辐亮度合理带；
C tau_rad = 1/A 的量级。
注意：A(σ_AJ)/A(σ_exp) 恒等于 σ 比（同一关系式两边），不作独立判据。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb210_band_strength.json")

LAM = 10.566664880207604e-6      # m（10P(20)）
DNU = 97.46e6                     # Hz（Voigt）
SIG_EXP = 2.5e-23                 # m^2（2.5e-19 cm^2）
SIG_AJ = 5.0405e-22               # m^2（5.04e-18 cm^2，A_J 口径）


def A_from_sigma(sig, lam=LAM, dnu=DNU):
    return 4 * math.pi ** 2 * dnu * sig / lam ** 2


def main():
    K = 4 * math.pi ** 2 * DNU / LAM ** 2
    A_exp = A_from_sigma(SIG_EXP)
    A_aj = A_from_sigma(SIG_AJ)
    res = {"K_per_m2_s": K, "A_exp": A_exp, "A_AJ": A_aj,
           "tau_rad_exp": 1 / A_exp, "tau_rad_AJ": 1 / A_aj,
           "ratio": A_aj / A_exp}

    checks = []
    checks.append(("A A(σ_exp) 在 1e-4–1e-2 s^-1", 1e-4 < A_exp < 1e-2, [A_exp]))
    checks.append(("A A(σ_AJ) 在 1e-2–1e-1 s^-1", 1e-2 < A_aj < 1e-1, [A_aj]))
    checks.append(("C τ_rad(σ_exp) 在 10–1e4 s", 10 < 1 / A_exp < 1e4, [1 / A_exp]))
    checks.append(("B 两个 A 的比值 15–25（口径差，非独立）", 15 < A_aj / A_exp < 25,
                   [A_aj / A_exp]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("K", K, "A_exp", A_exp, "A_AJ", A_aj, "tau", 1 / A_exp)
    print("saved", OUT)


if __name__ == "__main__":
    main()
