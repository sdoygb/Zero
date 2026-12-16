"""Zb209 能量与输运（R2）：T 的欠定性与 v_d 的迁移率闭合

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（要报的判定）。
A T：能量平衡方程的未知数与 T 的敏感性（判 T 是否可由 v 定）；
B v_d：mu = e/(m nu_m)、nu_m = n sigma_m vbar，与假定值比；
C n_e：j/(e v_d)；
D E：由 E/N 与密度反算场强。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb209_energy_transport.json")

KB = 1.380649e-23
E_CH = 1.602176634e-19
ME = 9.1093837e-31
TORR = 133.322368
P = 20 * TORR
T = 400.0
B_CM = 0.39027610642281646
KT_CM = T / 1.438776877


def fJ(J=19, T=T):
    kT = T / 1.438776877
    return (2 * J + 1) * math.exp(-B_CM * J * (J + 1) / kT) / (kT / B_CM)


def main():
    n = P / (KB * T)              # m^-3
    res = {"n_m3": n}

    # A T 的平衡方程与未知数
    # dT/dt = (2me/M) nu_e n_e (3/2)k (Te-T) - kappa grad^2 T  => 稳态
    # 未知：Te, kappa, 几何 L_c, nu_e；给定 T 仍有 >=3 个自由系数
    unk = ["T_e", "kappa", "L_c(几何)", "nu_e"]
    sens = {}
    for Tt in (380.0, 400.0, 420.0):
        sens[str(Tt)] = fJ(19, Tt)
    d_fJ_20K = (sens["420.0"] - sens["400.0"]) / sens["400.0"]
    res["A_T"] = {"unknowns": unk, "n_unknowns": len(unk),
                  "fJ_sens": sens, "rel_change_20K": d_fJ_20K}

    # B v_d 由迁移率
    sigma_m = 1e-19              # m^2（电子-中性动量转移，C）
    eps_e = 1.0                  # eV（电子平均能量，C）
    vbar = math.sqrt(8 * eps_e * E_CH / (math.pi * ME))
    nu_m = n * sigma_m * vbar
    mu_si = E_CH / (ME * nu_m)   # m^2/(V s)
    EN_Td = 30.0                 # E/N，C（1 Td = 1e-21 V m^2）
    E_field = EN_Td * 1e-21 * n  # V/m
    vd = mu_si * E_field         # m/s
    res["B_vd"] = {"sigma_m": sigma_m, "vbar": vbar, "nu_m": nu_m,
                   "mu_m2Vs": mu_si, "mu_cm2Vs": mu_si * 1e4,
                   "E_Vm": E_field, "E_Vcm": E_field / 100.0,
                   "v_d_cm_s": vd * 100.0}

    # C n_e
    j_si = 0.1 * 1e4             # A/m^2
    ne_m3 = j_si / (E_CH * vd)
    res["C_ne"] = {"n_e_cm3": ne_m3 / 1e6}

    checks = []
    checks.append(("A 能量平衡的未知数 >=3（T 不可由 v 定）", len(unk) >= 3, [len(unk)]))
    checks.append(("A f_J 的 20 K 敏感性在 1.5–3.5%", 0.015 < abs(d_fJ_20K) < 0.035, [d_fJ_20K]))
    checks.append(("B v_d 在 3e6–2e7 cm/s", 3e6 < vd * 100 < 2e7, [vd * 100]))
    checks.append(("B v_d 与假定 1e7 差 0.7–1.1 倍", 0.7 < (vd * 100) / 1e7 < 1.1,
                   [(vd * 100) / 1e7]))
    checks.append(("C n_e 在 5e10–1e11 cm^-3", 5e10 < ne_m3 / 1e6 < 1e11, [ne_m3 / 1e6]))
    checks.append(("D 场强在 100–250 V/cm", 100 < E_field / 100 < 250, [E_field / 100]))

    res["checks"] = [{"name": a, "pass": bool(b), "value": c} for a, b, c in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for a, b, c in checks:
        print(("PASS " if b else "FAIL ") + a, c)
    print("n", n, "E", E_field / 100, "vd", vd * 100, "ne", ne_m3 / 1e6)
    print("saved", OUT)


if __name__ == "__main__":
    main()
