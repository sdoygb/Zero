"""Zb206 只用锚 v 算四个 C：量纲桥、结构数筛查与 σ0 的绝热标度

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A 量纲桥：X = c_X v^n，四个 c_X 与库内结构数对表（5% 容差）；
B σ0：单位性上限 4π/k² 乘绝热因子 √(m_e/M)，与采用值 1e-20 m² 比；
C T：c_T = kT/v；
D P_LT：无量纲，v 不能触及；
E 产物退化：g ∝ σ0·n_e·τ，σ0 换成预测值后所需的 n_e·τ。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb206_v_anchor.json")

V_GEV = 246.22
E_CHARGE = 1.602176634e-19
V_J = V_GEV * 1e9 * E_CHARGE          # J
HBARC_JM = 3.16152677e-26             # J m
A_FM = 273.34                         # Zb103
A_M = A_FM * 1e-15

ME = 9.1093837e-31
AMU = 1.66053907e-27
M_CO2 = 44 * AMU
HC_EVCM = 1.239841984e-4              # eV cm
NU3_CM = 2349.3

SIG0 = 1e-20                          # m^2（Zb200 采用值）
NE = 6.24e16                          # m^-3（Zb205）
TAU = 3.70e-4                         # s
T_GAS = 400.0
KB = 1.380649e-23
P_LT = 1e-5
G0, G_MEAS = 5e-3, 8.887e-7           # cm^-1


def main():
    res = {}

    # 结构数候选（库内/标准）
    cands = {"alpha": 7.2973525693e-3, "1/alpha": 137.035999, "pi": math.pi,
             "sqrt2": math.sqrt(2), "2/3": 2 / 3, "5/9": 5 / 9, "2": 2.0,
             "4pi": 4 * math.pi, "me/v": ME * 2.99792458e8 ** 2 / V_J,
             "sqrt(me/mp)": math.sqrt(ME / 1.67262192e-27),
             "me/M(CO2)": ME / M_CO2, "sqrt(me/M)": math.sqrt(ME / M_CO2)}

    # A 四个 c_X
    c_sig = SIG0 * V_J ** 2 / HBARC_JM ** 2
    c_T = KB * T_GAS / V_J
    c_n = NE * A_M ** 3
    c_P = P_LT
    cx = {"sigma0": c_sig, "T": c_T, "n_e": c_n, "P_LT": c_P}
    res["A_cx"] = cx

    hits = []
    for name, c in cx.items():
        for cn, cv in cands.items():
            if 0.95 < c / cv < 1.05:
                hits.append((name, cn, c / cv))
    res["A_hits"] = hits

    # B sigma0：单位性 × 绝热因子
    E_exc = HC_EVCM * NU3_CM                       # eV（ν3 = 2349.3 cm^-1）
    k_e = math.sqrt(2 * ME * E_exc * E_CHARGE) / 1.054571817e-34   # m^-1
    sig_unitarity = 4 * math.pi / k_e ** 2         # m^2
    adiab = math.sqrt(ME / M_CO2)
    sig_pred = sig_unitarity * adiab
    res["B_sigma0"] = {"E_exc_eV": E_exc, "k_per_m": k_e, "unitarity_m2": sig_unitarity,
                       "adiabatic": adiab, "pred_m2": sig_pred, "used_m2": SIG0,
                       "ratio": SIG0 / sig_pred}

    # C T
    res["C_T"] = {"c_T": c_T, "log10": math.log10(c_T), "T_K": T_GAS}

    # D P_LT
    res["D_PLT"] = {"value": P_LT, "note": "dimensionless; v cannot enter"}

    # E 产物
    gap_old = G0 / G_MEAS
    gap_new = gap_old * SIG0 / sig_pred
    need_ne_tau = gap_new * NE * TAU
    res["E_product"] = {"gap_old": gap_old, "sigma_ratio": SIG0 / sig_pred,
                        "gap_new": gap_new, "need_ne_tau": need_ne_tau,
                        "ref_ne_tau": NE * TAU}

    checks = []
    checks.append(("A 四个 c_X 与库内结构数 0 命中（5% 容差）", len(hits) == 0, [hits]))
    checks.append(("B σ0 预测 = 单位性×√(m_e/M)，与采用值差 1.2–2.2 倍",
                   1.2 < SIG0 / sig_pred < 2.2, [sig_pred, SIG0 / sig_pred]))
    checks.append(("B 绝热因子在 1e-3–1e-2", 1e-3 < adiab < 1e-2, [adiab]))
    checks.append(("C c_T 不在结构数族内（|Δlog10|>0.05）",
                   min(abs(math.log10(c_T) - math.log10(v)) for v in cands.values()) > 0.05,
                   [c_T]))
    checks.append(("E 产物退化：新 σ0 下缺口 9e3–1e4 倍", 9e3 < gap_new < 1e4, [gap_new]))
    checks.append(("E 所需 n_e·τ 比参考大 5e3–2e4 倍", 5e3 < need_ne_tau / (NE * TAU) < 2e4,
                   [need_ne_tau / (NE * TAU)]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("cx", cx)
    print("sigma pred", sig_pred, "ratio", SIG0 / sig_pred, "gap_new", gap_new)
    print("saved", OUT)


if __name__ == "__main__":
    main()
