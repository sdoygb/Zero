"""Zb205 四个 C 的精确化：f_J、τ、n_e 的关系与 σ0 的不可推

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A f_J：玻尔兹曼＋转动配分（全 J 归一 / 核自旋限制只奇 J 两个口径）；
B n_e：由电流密度与漂移速度定（j/(e μ E)）；
C τ：由 LT 概率与碰撞率定（1/(P ν)）；
D σ0：所需值超过分子激发峰截面上界 ⟹ σ0 不能填 5.6e3 倍缺口；
E 所需电流密度：若缺口由 n_e 解释，需要的 j。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb205_c_precision.json")

HC_CM_K = 1.438776877          # cm K（1 cm^-1 = 1.4388 K）
B_ROT_CM = 0.39027610642281646  # Zb193
T = 400.0
KT_CM = T / HC_CM_K            # cm^-1

E_CHARGE = 1.602176634e-19
AMU = 1.66053907e-27


def f_J(J, restricted=False, T=T):
    kT = T / HC_CM_K
    e = B_ROT_CM * J * (J + 1)
    num = (2 * J + 1) * math.exp(-e / kT)
    q_all = kT / B_ROT_CM
    if restricted:
        q = 0.0
        for j in range(1, 400, 2):
            ej = B_ROT_CM * j * (j + 1) / kT
            if ej > 40:
                break
            q += (2 * j + 1) * math.exp(-ej)
    else:
        q = q_all
    return num / q, q


def main():
    res = {}

    # A f_J
    f19, Qall = f_J(19)
    f19r, Qodd = f_J(19, restricted=True)
    res["A_fJ"] = {"full": f19, "restricted": f19r, "Q_all": Qall, "Q_odd": Qodd,
                   "ratio": f19r / f19, "B_cm": B_ROT_CM, "T": T}
    # T 敏感度
    sens = {}
    for Tt in (350.0, 400.0, 450.0):
        v, _ = f_J(19, T=Tt)
        sens[str(Tt)] = v
    res["A_sens"] = sens

    # B n_e = j/(e v_d)；v_d 由 E/N≈30 Td 定（CO2 混合气典型值）
    j0, vd = 0.1, 1e7                  # A/cm^2, cm/s
    ne = j0 / (E_CHARGE * vd)          # cm^-3
    res["B_ne"] = {"j_A_cm2": j0, "v_d": vd, "E_over_N_Td": 30, "n_e": ne}

    # C tau = 1/(P nu_coll)
    n_m3, sig_m2, vbar = 3.621177431773028e23, 1.7006216816454805e-18, 438.7234084625189
    nu = n_m3 * sig_m2 * vbar
    tau = {}
    for P in (1e-4, 1e-5, 1e-6):
        tau[str(P)] = 1.0 / (P * nu)
    res["C_tau"] = {"nu_coll": nu, "tau_ms": {k: v * 1e3 for k, v in tau.items()}}

    # D 所需 sigma0
    g_meas, g0 = 8.887e-7, 5e-3
    ratio = g0 / g_meas
    sig0_used = 1e-16                 # cm^2
    sig0_need = sig0_used * ratio     # cm^2
    sig0_max = 1e-15                  # cm^2（分子激发峰截面的宽松上界）
    res["D_sigma0"] = {"g_meas": g_meas, "g0": g0, "ratio": ratio,
                       "sig0_used_cm2": sig0_used, "sig0_need_cm2": sig0_need,
                       "sig0_max_cm2": sig0_max, "excess": sig0_need / sig0_max}

    # E 所需电流密度（若缺口由 n_e 解释）
    ne_need = 1e10 * ratio            # cm^-3
    j_need = E_CHARGE * ne_need * vd  # A/cm^2（v_d 同上）
    res["E_ne_need"] = {"n_e_need": ne_need, "j_need_A_cm2": j_need}

    checks = []
    checks.append(("A f_J(19) 全 J 归一 = 0.0321（±0.2%）", abs(f19 - 0.03211) < 0.2e-4, [f19]))
    checks.append(("A 核自旋限制（只奇 J）f_J 加倍（1.9–2.1）",
                   1.9 < f19r / f19 < 2.1, [f19r / f19, f19r]))
    checks.append(("B j=0.1 A/cm2、v_d=1e7 给 n_e 在 1e10–1e11 cm^-3", 1e10 < ne < 1e11, [ne]))
    checks.append(("C τ(P=1e-5) = 0.370 ms（±2%）", abs(tau["1e-05"] * 1e3 - 0.370) < 0.008,
                   [tau["1e-05"] * 1e3]))
    checks.append(("D 所需 σ0 超上界 >100 倍（σ0 不能填缺口）", sig0_need / sig0_max > 100,
                   [sig0_need / sig0_max, sig0_need]))
    checks.append(("E 所需 j > 10 A/cm^2（j 也不能单独填缺口）", j_need > 10, [j_need]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("A f19", f19, "restricted", f19r, "Q", Qall, Qodd)
    print("B ne", ne, "C tau_ms", tau, "D excess", sig0_need / sig0_max, "E j", j_need)
    print("saved", OUT)


if __name__ == "__main__":
    main()
