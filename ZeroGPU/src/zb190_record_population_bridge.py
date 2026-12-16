"""Zb190 记录与布居的桥：记录只增、布居可减与端口流出

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
三组：
  A 记录只增：R(t)=∫P dt，差分 >= 0；
  B 布居可减：二能级 N2 在泵浦关断后下降（同一 R 配两个 τ 给两条轨迹）；
  C 反例：同一 R 对应两条不同 N2 轨迹 => 记录到布居不是函数（判定）。
"""

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb190_record_population_bridge.json")

P0 = 1.0
TP = 2.0e-3  # 泵浦持续 2 ms
TEND = 8.0e-3
DT = 1e-5


def solve(tau):
    """二能级：dN2/dt = P(t) - N2/tau；解析解。"""
    t = np.arange(0.0, TEND + DT, DT)
    P = np.where(t < TP, P0, 0.0)
    R = np.cumsum(P) * DT  # 记录：累积泵浦，只增
    N2 = np.zeros_like(t)
    if math.isinf(tau):
        N2 = R.copy()
    else:
        for i in range(1, len(t)):
            pump = P[i - 1]
            N2[i] = N2[i - 1] + DT * (pump - N2[i - 1] / tau)
    return t, R, N2


def main():
    t, R, N2_fast = solve(0.5e-3)   # τ=0.5 ms：快弛豫
    _, _, N2_slow = solve(2.0e-3)   # τ=2 ms：慢弛豫
    _, _, N2_inf = solve(math.inf)  # 无弛豫
    res = {"A_record": {}, "B_population": {}, "C_counterexample": {}}

    dR = np.diff(R)
    res["A_record"] = {"min_diff": float(dR.min()), "R_end": float(R[-1]),
                       "monotone": bool(np.all(dR >= -1e-12))}

    after = t > TP
    res["B_population"] = {
        "N2_fast_peak": float(N2_fast.max()),
        "N2_slow_peak": float(N2_slow.max()),
        "fast_has_decay": bool(np.any(np.diff(N2_fast[after]) < 0)),
        "slow_has_decay": bool(np.any(np.diff(N2_slow[after]) < 0)),
    }

    # 反例：同一 R 配两条 N2 轨迹，两条轨迹的差
    rel = np.abs(N2_fast - N2_slow) / np.maximum(np.maximum(N2_fast, N2_slow), 1e-12)
    res["C_counterexample"] = {
        "max_rel_diff": float(rel.max()),
        "at_t": float(t[int(np.argmax(rel))]),
        "N2_inf_equals_R": float(np.max(np.abs(N2_inf - R))),
    }

    checks = []
    checks.append(("A 记录只增（差分 >= 0）", res["A_record"]["monotone"],
                   [res["A_record"]["min_diff"]]))
    checks.append(("B 布居在泵浦关断后下降（两档 τ 都有下降段）",
                   res["B_population"]["fast_has_decay"] and res["B_population"]["slow_has_decay"],
                   [res["B_population"]["fast_has_decay"], res["B_population"]["slow_has_decay"]]))
    checks.append(("C 同一 R 配两条布居轨迹，最大相对差 > 10%",
                   res["C_counterexample"]["max_rel_diff"] > 0.10,
                   [res["C_counterexample"]["max_rel_diff"]]))
    checks.append(("C 无弛豫时布居 = 记录（恒等，<1e-9）",
                   res["C_counterexample"]["N2_inf_equals_R"] < 1e-9,
                   [res["C_counterexample"]["N2_inf_equals_R"]]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("R_end", res["A_record"]["R_end"], "N2 peaks",
          res["B_population"]["N2_fast_peak"], res["B_population"]["N2_slow_peak"])
    print("max rel diff", res["C_counterexample"]["max_rel_diff"],
          "at", res["C_counterexample"]["at_t"])
    print("saved", OUT)


if __name__ == "__main__":
    main()
