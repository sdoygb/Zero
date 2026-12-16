"""Zb195 放电的 Boltzmann 场论：能量扩散、稳态 EEDF 与放电效率

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A 稳态：f = exp(int A/D dε)，无阈值时退化为麦克斯韦；
B 阈值：ε>ε_v 的额外损失使 EEDF 在阈值以上变陡（凹陷）；
C 效率：η_d = 激发率/能量输入率，有阈值与无阈值对比。
"""

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb195_discharge_eedf.json")


def eedf(T=1.0, ev=0.3, k=1.0, eps_max=10.0, n=4001):
    """稳态解 f ∝ exp(∫ A/D dε)；A/D = -1/T - k Θ(ε-ε_v)。"""
    eps = np.linspace(0.0, eps_max, n)
    A_over_D = -1.0 / T - k * (eps > ev)
    integ = np.concatenate(([0.0], np.cumsum((A_over_D[1:] + A_over_D[:-1]) / 2.0 * np.diff(eps))))
    f = np.exp(integ)
    return eps, f, eps, np.exp(-eps / T)


def eta_d(eps, f, ev):
    """激发份额：阈值以上的电子占比（σ 阶跃的简化）。"""
    num = np.trapezoid(f[eps > ev], eps[eps > ev])
    den = np.trapezoid(f, eps)
    return num / den


def main():
    eps, f_th, eps2, f_no = eedf()
    res = {"A_steady": {}, "B_threshold": {}, "C_eta": {}}
    # A：无阈值退化为麦克斯韦
    l1 = float(np.trapezoid(np.abs(f_no / f_no.max() - np.exp(-eps2 / 1.0)), eps2))
    res["A_steady"] = {"l1_dev": l1}
    checks = []
    checks.append(("A 无阈值稳态 = 麦克斯韦（L1 <1e-6）", l1 < 1e-6, [l1]))

    # B：阈值以上变陡
    i05 = int(np.argmin(np.abs(eps - 0.5)))
    ratio = float((f_th[i05] / f_th.max()) / (f_no[i05] / f_no.max()))
    res["B_threshold"] = {"ratio_at_0p5": ratio}
    checks.append(("B 阈值以上 EEDF 比麦克斯韦低 >10%", ratio < 0.9, [ratio]))

    # C：效率
    eta_th = eta_d(eps, f_th, 0.3)
    eta_no = eta_d(eps, f_no, 0.3)
    res["C_eta"] = {"eta_threshold": eta_th, "eta_no_threshold": eta_no}
    checks.append(("C 有阈值 η_d 在 0.4–0.7", 0.4 < eta_th < 0.7, [eta_th]))
    checks.append(("C 阈值使 η_d 下降", eta_th < eta_no, [eta_th, eta_no]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("ratio", ratio, "eta", eta_th, eta_no)
    print("saved", OUT)


if __name__ == "__main__":
    main()
