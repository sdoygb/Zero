"""Zb199 多模竞争：均匀加宽的单模选择 vs 非均匀的烧孔共存

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A 均匀：共享反转 -> 两模竞争 -> 单模存活；
B 非均匀：各模独立烧孔 -> 两模共存；
C 均匀稳态的饱和反转 = 1/A1；
D 非均匀的稳态布居 = 100(A_i-1)。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb199_mode_competition.json")

A1 = 10.0                                   # 中心模小信号增益（泵浦 10x 阈值）
DNU_H = 57.0e6                              # 均匀线宽 57 MHz
DNU_OFF = 100.0e6                           # 模 2 偏 100 MHz
A2 = A1 / (1.0 + (DNU_OFF / DNU_H) ** 2)
P = 10.0                                    # 泵浦速率
SAT = 0.1                                   # 饱和系数
T_END, DT = 80.0, 0.01


def rk4(rhs, s, dt):
    k1 = rhs(s)
    k2 = rhs([x + 0.5 * dt * y for x, y in zip(s, k1)])
    k3 = rhs([x + 0.5 * dt * y for x, y in zip(s, k2)])
    k4 = rhs([x + dt * y for x, y in zip(s, k3)])
    return [x + dt / 6.0 * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(s, k1, k2, k3, k4)]


def rhs_uniform(s):
    dN, N1, N2 = s
    ddN = P * (1.0 - dN) - dN * SAT * (N1 + N2)
    return [ddN, (A1 * dN - 1.0) * N1, (A2 * dN - 1.0) * N2]


def rhs_inhom(s):
    d1, d2, N1, N2 = s
    return [P * (1.0 - d1) - d1 * SAT * N1,
            P * (1.0 - d2) - d2 * SAT * N2,
            (A1 * d1 - 1.0) * N1,
            (A2 * d2 - 1.0) * N2]


def main():
    su = [1.0, 1e-3, 1e-3]
    si = [1.0, 1.0, 1e-3, 1e-3]
    for _ in range(int(T_END / DT)):
        su = rk4(rhs_uniform, su, DT)
        si = rk4(rhs_inhom, si, DT)
    dNu, N1u, N2u = su
    d1i, d2i, N1i, N2i = si
    ratio_u = N2u / N1u
    ratio_i = N2i / N1i
    N1_pred = P * (1 - 1 / A1) / (SAT / A1)
    N2_pred = P * (1 - 1 / A2) / (SAT / A2)
    res = {"A_uniform": {"dN": dNu, "N1": N1u, "N2": N2u, "ratio": ratio_u},
           "B_inhom": {"dN1": d1i, "dN2": d2i, "N1": N1i, "N2": N2i, "ratio": ratio_i},
           "C_saturation": {"dN_pred": 1 / A1},
           "D_pop": {"N1_pred": N1_pred, "N2_pred": N2_pred},
           "params": {"A1": A1, "A2": A2, "dnu_h_MHz": DNU_H / 1e6,
                      "dnu_off_MHz": DNU_OFF / 1e6}}
    checks = []
    checks.append(("A 均匀加宽：模 2 熄灭（N2/N1 < 1e-3）", ratio_u < 1e-3, [ratio_u]))
    checks.append(("B 非均匀：两模共存（N2/N1 > 0.1）", ratio_i > 0.1, [ratio_i]))
    checks.append(("C 均匀稳态反转 = 1/A1（±1%）", abs(dNu - 1 / A1) < 0.01 * (1 / A1),
                   [dNu, 1 / A1]))
    checks.append(("D 非均匀布居与预测一致（±5%）",
                   abs(N1i - N1_pred) < 0.05 * N1_pred, [N1i, N1_pred]))
    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("A2", A2, "uniform", su, "ratio", ratio_u, "inhom", si, "ratio", ratio_i)
    print("saved", OUT)


if __name__ == "__main__":
    main()
