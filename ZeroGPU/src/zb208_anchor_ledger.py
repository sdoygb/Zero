"""Zb208 锚总账（第 1 轮）：激光链全部外部量的来源表与可算部分

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（要报的判定）。
本脚本只做两件事：①把每个量的值算出来（能算的）；②给每项标档位（导出／关系导出／C／I／锚）。
不混用同名异义量：sigma0 是电子碰撞激发截面，sigma_peak 是光学受激截面。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb208_anchor_ledger.json")

# ---- 锚与库内结构 ----
V_GEV = 246.22
A_FM = 273.34
A0 = 5.29177210903e-11
ME = 9.1093837e-31
AMU = 1.66053907e-27
M_CO2 = 44.0 * AMU
MU = 22.0 * AMU
HBARC_EVFM = 197.3269804

# ---- 分子量（Zc040 / Zb204）----
B_CM = 0.39027610642281646
NU3_CM = 2349.3
HC_EVCM = 1.239841984e-4
DE_J = HC_EVCM * NU3_CM * 1.602176634e-19
# 激光跃迁（10P(20)）与 ν3 量子是两个对象：前者 946.37 cm^-1，后者 2349.3 cm^-1
NU_LASER_CM = 946.3724
DE_LASER = HC_EVCM * NU_LASER_CM * 1.602176634e-19   # J
LAM_M = 6.62607015e-34 * 2.99792458e8 / DE_LASER     # m

# ---- 环境/工程（C 或 I）----
T_GAS = 400.0
KB = 1.380649e-23
P_TORR = 20.0
J_CURRENT = 0.1          # A/cm^2
V_DRIFT = 1e7            # cm/s
SIG0_USED = 1e-20        # m^2（电子碰撞，Zb200 采用）
SIG_PEAK = 2.5e-23       # m^2（光学受激，Zb201/Zb204 采用）
TAU_UPPER = 3.70e-4      # s（工程上限寿命）
TAU_LT = 0.0791          # s（Zb207 的 LT 值）
NU_COLL = 2.7006e8       # s^-1

items = []


def add(key, value, unit, grade, note, script=""):
    items.append({"key": key, "value": value, "unit": unit, "grade": grade,
                  "note": note, "script": script})


def main():
    # 1 锚
    add("v", V_GEV, "GeV", "锚", "弱电真空期望值；唯一有量纲锚")
    add("a", A_FM, "fm", "锚（派生）", "格距，Zb103 §1 由 v 定")

    # 2 分子量
    add("B_rot", B_CM, "cm^-1", "导出(I: 刚性转子)", "Zc040/Zb204 §1")
    add("dE_v3", DE_J / 1.602176634e-19, "eV", "导出", "nu3 = 2349.3 cm^-1")
    add("lambda", LAM_M * 1e6, "um", "导出", "hc/dE_laser（10P(20)）")
    add("mu", MU / AMU, "u", "导出(质量谱)", "CO2-CO2 约化质量")
    add("M", M_CO2 / AMU, "u", "导出(质量谱)", "CO2 分子质量")

    # 3 f_J 两口径
    kT = T_GAS / 1.438776877  # cm^-1
    Q_all = kT / B_CM
    f19 = 39 * math.exp(-B_CM * 19 * 20 / kT) / Q_all
    Q_odd = sum((2 * j + 1) * math.exp(-B_CM * j * (j + 1) / kT)
                for j in range(1, 200, 2))
    f19r = 39 * math.exp(-B_CM * 19 * 20 / kT) / Q_odd
    add("f_J", f19, "1", "导出(C: T)", "全 J 归一；核自旋口径 x%.3f" % (f19r / f19))
    add("f_J_restricted", f19r, "1", "导出(C: T)", "ν3 只奇 J（16O 自旋 0）")

    # 4 线宽
    nu_laser = DE_LASER / 6.62607015e-34
    dnu_D = 2 * nu_laser * math.sqrt(2 * KB * T_GAS * math.log(2) /
                                    (M_CO2 * 2.99792458e8 ** 2))
    add("dnu_D", dnu_D / 1e6, "MHz", "导出(C: T, M)", "多普勒宽")
    add("dnu_coll", 57.33, "MHz", "C", "20 Torr 碰撞宽（外部标定）")
    add("dnu_V", 97.46, "MHz", "导出(C: 碰撞宽)", "Voigt 精确卷积")

    # 5 截面：电子（Zb206）与光学（Zb201）——不混用
    k_e = math.sqrt(2 * ME * DE_J) / 1.054571817e-34
    sig0_pred = 4 * math.pi / k_e ** 2 * math.sqrt(ME / M_CO2)
    add("sigma0_e", sig0_pred, "m^2", "导出(C: 绝热)", "单位性 x sqrt(me/M)")
    add("sigma_peak_opt", SIG_PEAK, "m^2", "C", "光学受激截面（与 sigma0 不同对象）")

    # 6 LT 与 tau
    rho = A0 / 2
    inner = (2 * math.pi ** 2 * MU * DE_J * rho ** 2 /
             (1.054571817e-34 * 6.62607015e-34)) * (DE_J / (2 * KB * T_GAS))
    P_LT = math.exp(-1.5 * inner ** (1.0 / 3.0))
    tau_LT_calc = 1.0 / (P_LT * NU_COLL)
    add("P_LT", P_LT, "1", "导出(C: rho)", "rho = a0/2（Zc042 命题 4.1）")
    add("tau_LT", tau_LT_calc, "s", "关系导出(rho 为 C)", "1/(P nu_coll)")
    add("tau_eng", TAU_UPPER, "s", "C", "工程上限寿命（流形）")

    # 7 n_e
    ne = J_CURRENT / (1.602176634e-19 * V_DRIFT)
    add("n_e", ne, "cm^-3", "关系导出(j, v_d 为 I/C)", "j/(e v_d)")

    # 8 派生工程量
    hn = DE_LASER
    Is_eng = hn / (SIG_PEAK * TAU_UPPER) / 1e4   # W/cm^2
    Is_lt = hn / (SIG_PEAK * tau_LT_calc) / 1e4
    add("I_s(tau_eng)", Is_eng, "W/cm^2", "导出(C: tau, sigma_peak)", "h nu/(sigma tau)")
    add("I_s(tau_LT)", Is_lt, "W/cm^2", "导出", "tau 取 LT 值")

    # 9 缺口
    gap_ref = 5626.0
    g_ratio = (sig0_pred / SIG0_USED) * (tau_LT_calc / TAU_UPPER)
    add("gap_after_sigma_tau", gap_ref / g_ratio, "1", "判定", "Zb206+Zb207 联合")

    checks = []
    checks.append(("f_J 全 J 归一 = 0.0321", abs(f19 - 0.0321) < 2e-4, [f19]))
    checks.append(("f_J 核自旋口径比值 1.9–2.1", 1.9 < f19r / f19 < 2.1, [f19r / f19]))
    checks.append(("lambda 在 10.5–10.6 um", 10.5 < LAM_M * 1e6 < 10.6, [LAM_M * 1e6]))
    checks.append(("dnu_D 在 60–62 MHz", 60 < dnu_D / 1e6 < 62, [dnu_D / 1e6]))
    checks.append(("sigma0 在 5–7e-21 m^2", 5e-21 < sig0_pred < 7e-21, [sig0_pred]))
    checks.append(("P_LT 在 1e-9–1e-7", 1e-9 < P_LT < 1e-7, [P_LT]))
    checks.append(("tau_LT 在 10–500 ms", 0.01 < tau_LT_calc < 0.5, [tau_LT_calc]))
    checks.append(("n_e 在 1e10–1e11 cm^-3", 1e10 < ne < 1e11, [ne]))
    checks.append(("联合缺口 20–100", 20 < gap_ref / g_ratio < 100, [gap_ref / g_ratio]))

    res = {"items": items,
           "checks": [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]}
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    for it in items:
        print(f"{it['key']:22s} {it['value']:.6g} {it['unit']:8s} [{it['grade']}]")
    print("saved", OUT)


if __name__ == "__main__":
    main()
