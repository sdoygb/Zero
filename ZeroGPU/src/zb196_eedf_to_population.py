"""Zb196 从 EEDF 到布居：激发速率、反转与增益的闭环判定

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A EEDF -> k_exc：阈值阶跃截面的激发速率常数；
B k_exc -> N_001：稳态布居（n_e=1e10 cm^-3、N_CO2=1e16 cm^-3、tau=0.37 ms）；
C N_001 -> 反转 -> 增益：与 Zb188 的 g0=0.5%/cm（dN=2e16）对照；
D 所需 n_e：使增益达到 g0 的电子密度。
"""

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb196_eedf_to_population.json")

ME = 9.1093837015e-31
E_CHARGE = 1.602176634e-19


def eedf(T=1.0, ev=0.3, k=1.0, eps_max=10.0, n=4001):
    eps = np.linspace(0.0, eps_max, n)
    A_over_D = -1.0 / T - k * (eps > ev)
    integ = np.concatenate(([0.0], np.cumsum((A_over_D[1:] + A_over_D[:-1]) / 2.0 * np.diff(eps))))
    f = np.exp(integ)
    return eps, f


def k_exc(eps, f, ev=0.3, sigma0=1e-16):
    """sigma0 单位 cm^2；v 用 cm/s。"""
    v = np.sqrt(2.0 * eps * E_CHARGE / ME) * 100.0  # cm/s
    num = np.trapezoid(v[eps > ev] * f[eps > ev], eps[eps > ev])
    den = np.trapezoid(f, eps)
    return sigma0 * num / den


def main():
    eps, f = eedf()
    k = k_exc(eps, f)
    n_e, N_CO2, tau = 1e10, 1e16, 3.7e-4   # cm^-3, cm^-3, s
    N001 = k * n_e * N_CO2 * tau          # cm^-3
    f_J = 0.03211
    dN_line = f_J * N001                  # 单条转动线
    sigma = 2.5e-19                       # cm^2
    g = sigma * dN_line                   # cm^-1
    g0 = 5e-3                             # Zb188 假设
    ne_need = n_e * g0 / g

    res = {"A": {"k_exc": k}, "B": {"N001": N001, "n_e": n_e, "N_CO2": N_CO2, "tau": tau},
           "C": {"dN_line": dN_line, "g": g, "g0": g0, "ratio": g0 / g},
           "D": {"n_e_need": ne_need}}
    checks = []
    checks.append(("A k_exc 在 1e-9–1e-8 cm^3/s", 1e-9 < k < 1e-8, [k]))
    checks.append(("B N_001（n_e=1e10）< 1e15 cm^-3", N001 < 1e15, [N001]))
    checks.append(("C 增益比 Zb188 的 g0 小 >100 倍", g0 / g > 100.0, [g0 / g]))
    checks.append(("D 所需 n_e > 1e12 cm^-3（超出典型放电）", ne_need > 1e12, [ne_need]))
    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("k_exc", k, "N001", N001, "dN", dN_line, "g", g, "ne_need", ne_need)
    print("saved", OUT)


if __name__ == "__main__":
    main()
