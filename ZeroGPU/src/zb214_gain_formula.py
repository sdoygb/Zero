"""Zb214 通用增益公式：配比、温度与线型的闭式 + 等增益曲线

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（要报的判定）。
A f_J(T)、Δν_D(T)、Voigt 峰 g_V(0) 的闭式与数值表；
B 纯 CO2 的 g(1,T) 与等增益配比 x*(T)（以 g(1,373K)=0.5% 归一）；
C 四组配比 × 四个温度的 g 表；
D 判据：x*(373)=1；g 随 T 单调降；x* 在 T<373 时 <1。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb214_gain_formula.json")

B_CM = 0.39027610642281646
KB = 1.380649e-23
TORR = 133.322368
P = 20 * TORR
J = 19
SIG_L = 2.5e-19          # cm^2，Lorentz 归一化（Zb201 标定）
G0 = 0.5e-2              # cm^-1
T_REF = 373.0


def fJ(T, J=J):
    kT = T / 1.438776877
    Q = kT / B_CM
    return (2 * J + 1) * math.exp(-B_CM * J * (J + 1) / kT) / Q


def dnu_D(T):
    return 61.27 * math.sqrt(T / 400.0)


def voigt_peak(T, dnu_L=57.33):
    g_fwhm = dnu_D(T)
    sigma = g_fwhm / (2 * math.sqrt(2 * math.log(2)))
    a = (dnu_L / 2.0) / (sigma * math.sqrt(2))
    H = math.exp(a * a) * math.erfc(a)
    return H / (sigma * math.sqrt(2 * math.pi))          # MHz^-1


def g_pure(T):
    """纯 CO2 的估计增益（cm^-1）：sigma_L 按 Voigt 峰的 T 依赖修正。"""
    N_cm3 = (P / (KB * T)) / 1e6
    r400 = voigt_peak(400.0) / (2.0 / (math.pi * 97.46))   # 400 K 的 Voigt/Lorentz
    return SIG_L * r400 * (voigt_peak(T) / voigt_peak(400.0)) * fJ(T) * N_cm3


def main():
    res = {"formula": "gj = (lam^2/8pi)*A*(x*p/(kB*T))*fJ(T)*gV0(T)*eta"}

    Ts = [200, 250, 300, 350, 373, 400, 450, 500, 550, 600]
    tab = {}
    for T in Ts:
        g = g_pure(T)
        tab[str(T)] = {"fJ": fJ(T), "dnuD": dnu_D(T), "gV0": voigt_peak(T),
                       "g_pure": g, "x_star": G0 / g}
    res["table_T"] = tab

    # 归一：纯 CO2 在 373 K 给 0.5%
    scale = G0 / g_pure(T_REF)
    res["scale"] = scale
    xs = {}
    for T in Ts:
        xs[str(T)] = scale * G0 / g_pure(T)
    res["x_star_norm"] = xs

    mix = [1.0, 0.5, 0.25, 0.125]
    grid = {}
    for x in mix:
        for T in (300, 373, 400, 500):
            grid["x%.3f_T%d" % (x, T)] = x * g_pure(T)
    res["grid"] = grid

    # D 无参数预言（A 抵消）：支线形状与最强线位置
    nu20_cm = 1e4 / 10.566664880207604
    B2 = 2 * B_CM

    def gJ(Jx, T):
        nu_cm = nu20_cm - B2 * (Jx - 20)
        lam = 1e-2 / nu_cm
        kT = T / 1.438776877
        Q = kT / B_CM
        f = (2 * Jx + 1) * math.exp(-B_CM * Jx * (Jx + 1) / kT) / Q
        gV = voigt_peak(T) * (1e4 / 10.566664880207604) / nu_cm
        return lam ** 2 * f * gV

    branch = {}
    for Jx in (16, 18, 20, 22):
        branch[Jx] = gJ(Jx, 400.0) / gJ(20, 400.0)
    res["branch"] = branch
    grid_js = list(range(10, 31))
    Jmax400 = max(grid_js, key=lambda j: gJ(j, 400.0))
    Jmax300 = max(grid_js, key=lambda j: gJ(j, 300.0))
    res["Jmax_400"] = Jmax400
    res["Jmax_300"] = Jmax300
    res["ratio_300_400"] = g_pure(300.0) / g_pure(400.0)

    checks = []
    # T_opt 与 x_min：g_pure 的最大值与达到 0.5% 所需的最小配比
    Ts_grid = [200 + 2 * i for i in range(101)]
    gmax_T = max(g_pure(T) for T in Ts_grid)
    T_opt = max(Ts_grid, key=g_pure)
    res["T_opt"] = T_opt
    res["gmax_over_T"] = gmax_T
    res["x_min"] = G0 / gmax_T
    checks.append(("A x*(373) 在 0.95–1.0（T*≈373）", 0.95 < xs[str(373)] < 1.0,
                   [xs[str(373)]]))
    checks.append(("A g 随 T 单调降（373->500）",
                   g_pure(500) < g_pure(400) < g_pure(373), [g_pure(500), g_pure(373)]))
    checks.append(("B T<373 的 x* < 1（取 300 K）", xs["300"] < 1, [xs["300"]]))
    checks.append(("B T>373 的 x* > 1（取 450 K）", xs["450"] > 1, [xs["450"]]))
    checks.append(("B x_min 在 0.3–0.5（任何温度都达不到 0.5% 以下的配比没有）",
                   0.3 < res["x_min"] < 0.5, [res["x_min"]]))
    checks.append(("B T_opt 在 190–230 K", 190 < T_opt < 230, [T_opt, gmax_T]))
    checks.append(("C 1:1:8 在 300 K 的增益 <0.2%/cm", grid["x0.125_T300"] < 2e-3,
                   [grid["x0.125_T300"]]))
    checks.append(("D 最强线在 400 K 落在 J=19–20（P(20)）", Jmax400 in (19, 20),
                   [Jmax400]))
    checks.append(("D 最强线在 300 K 落到 J=15–17", 15 <= Jmax300 <= 17, [Jmax300]))
    checks.append(("D P(18)/P(20) 在 0.97–1.03", 0.97 < branch[18] < 1.03, [branch[18]]))
    checks.append(("D 300/400 K 的比值 1.5–1.7", 1.5 < res["ratio_300_400"] < 1.7,
                   [res["ratio_300_400"]]))
    checks.append(("C 纯 CO2 在 300 K 的增益 >0.6%/cm", grid["x1.000_T300"] > 6e-3,
                   [grid["x1.000_T300"]]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("scale", scale)
    print("T_opt", T_opt, "gmax", gmax_T, "x_min", res["x_min"])
    for T in Ts:
        print(T, "fJ=%.5f gV0=%.5f g=%.4f x*=%.3f" %
              (tab[str(T)]["fJ"], tab[str(T)]["gV0"], tab[str(T)]["g_pure"], xs[str(T)]))
    print("branch", {k: round(v, 4) for k, v in branch.items()})
    print("Jmax 400/300", Jmax400, Jmax300)
    print("ratio300/400", res["ratio_300_400"])
    print("saved", OUT)


if __name__ == "__main__":
    main()
