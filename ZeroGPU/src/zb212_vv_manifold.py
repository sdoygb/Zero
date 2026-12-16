"""Zb212 V-V 与流形弛豫（R5）：近共振转移、最低模 V-T 与 tau 的区间

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（要报的判定）。
同一 LT 指数式用于三个量子：单量子 ν3（2349）、最低模 ν2（667）、近共振 2ν2-ν1（103）。
A 三个 P 与相应的 1/(P nu_coll)；
B 流形排空的瓶颈（最低模 V-T）与单量子 ν3 的上下界；
C 工程 tau 是否落在区间内；
D 泵浦盈额在最坏（τ 取上界）与最好（下界）时的取值。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb212_vv_manifold.json")

HC_EVCM = 1.239841984e-4
E_CH = 1.602176634e-19
MU = 22 * 1.66053907e-27
A0 = 5.29177210903e-11
RHO = A0 / 2
KB = 1.380649e-23
T = 400.0
HBAR = 1.054571817e-34
H = 6.62607015e-34
NU_COLL = 2.7006e8
SIG0 = 5.8039223555846175e-21
NE = 7.92e10
VBAR = 6.69e7
TAU_ENG = 3.70e-4


def P_lt(nu_cm):
    dE = HC_EVCM * nu_cm * E_CH
    inner = (2 * math.pi ** 2 * MU * dE * RHO ** 2 / (HBAR * H)) * (dE / (2 * KB * T))
    return math.exp(-1.5 * inner ** (1.0 / 3.0))


def main():
    table = {}
    for name, nu in (("v3", 2349.3), ("v1", 1388.2), ("2v2-v1", 103.1), ("v2", 667.4)):
        P = P_lt(nu)
        table[name] = {"nu_cm": nu, "P": P, "tau_s": 1.0 / (P * NU_COLL)}

    res = {"table": table}
    tau_hi = table["v3"]["tau_s"]      # 单量子 V-T 上界
    tau_lo = table["v2"]["tau_s"]      # 流形排空（最低模 V-T）下界
    res["tau_hi"] = tau_hi
    res["tau_lo"] = tau_lo
    res["tau_vv"] = table["2v2-v1"]["tau_s"]

    k = SIG0 * 1e4 * VBAR
    res["excess_at_lo"] = k * NE * tau_lo
    res["excess_at_hi"] = k * NE * tau_hi
    # 由实测增益 + 饱和上限反推 tau 的下界：k n_e tau >= 1
    tau_min = 1.0 / (k * NE)
    res["tau_min_s"] = tau_min
    # 工程 tau 下的增益（未饱和）
    N_cm3 = 4.8282499027631206e17
    N001_eng = k * NE * N_cm3 * TAU_ENG
    f_all, f_res = 0.03211427671808263, 0.06419854000000000
    res["g_at_tau_eng_all"] = 2.5e-19 * f_all * N001_eng
    res["g_at_tau_eng_res"] = 2.5e-19 * f_res * N001_eng
    res["tau_eng_inside"] = bool(tau_min < TAU_ENG < tau_hi)

    checks = []
    checks.append(("A P(近共振 103) 在 0.05–0.3", 0.05 < table["2v2-v1"]["P"] < 0.3,
                   [table["2v2-v1"]["P"]]))
    checks.append(("A P(ν2 667) 在 1e-4–5e-3", 1e-4 < table["v2"]["P"] < 5e-3,
                   [table["v2"]["P"]]))
    checks.append(("B τ 下界 1–20 μs", 1e-6 < tau_lo < 2e-5, [tau_lo]))
    checks.append(("B τ 上界 10–200 ms", 0.01 < tau_hi < 0.2, [tau_hi]))
    checks.append(("C 增益定出的 τ 下界在 2–5 ms", 2e-3 < tau_min < 5e-3, [tau_min]))
    checks.append(("D 工程 τ 的增益低于实测（0.02–0.15 %/cm）",
                   2e-4 < res["g_at_tau_eng_res"] < 1.5e-3, [res["g_at_tau_eng_res"]]))
    checks.append(("E τ 下界小于 LT 上界", tau_min < tau_hi, [tau_min, tau_hi]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    for kk, vv in table.items():
        print(kk, vv)
    print("excess lo/hi", res["excess_at_lo"], res["excess_at_hi"])
    print("tau_min", res["tau_min_s"], "g@eng", res["g_at_tau_eng_all"], res["g_at_tau_eng_res"])
    print("saved", OUT)


if __name__ == "__main__":
    main()
