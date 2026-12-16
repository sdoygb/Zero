"""Zb198 横模与几何填充：束腰、光阑损耗与 eta_mode 的口径

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A 稳定条件：g1 g2 = 0.5；
B 束腰：平凹腔 w0；
C 几何填充：eta = w0^2/a^2；
D 口径：eta=0.8 对应的管半径。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb198_transverse_modes.json")

LAM = 10.6e-6
L = 1.0
R1 = float("inf")
R2 = 2.0 * L
A_TUBE = 5e-3          # 管半径 5 mm


def w0_plane_concave():
    g1 = 1.0 - L / R1 if math.isfinite(R1) else 1.0
    g2 = 1.0 - L / R2
    num = math.sqrt(g1 * g2 * (1.0 - g1 * g2))
    den = g1 + g2 - 2.0 * g1 * g2
    return g1 * g2, math.sqrt(LAM * L / math.pi * num / den)


def main():
    g1g2, w0 = w0_plane_concave()
    eta = w0 ** 2 / A_TUBE ** 2
    a_need = w0 / math.sqrt(0.8)
    fc = A_TUBE ** 2 / (LAM * L)
    res = {"A": {"g1g2": g1g2}, "B": {"w0_m": w0, "w0_mm": w0 * 1e3},
           "C": {"eta_geom": eta, "a_tube_mm": A_TUBE * 1e3},
           "D": {"a_need_mm": a_need * 1e3, "d_need_mm": 2 * a_need * 1e3},
           "E": {"Fresnel_number": fc}}
    checks = []
    checks.append(("A 稳定条件 0 < g1g2 < 1", 0.0 < g1g2 < 1.0, [g1g2]))
    checks.append(("B 束腰 1–3 mm", 1.0e-3 < w0 < 3.0e-3, [w0 * 1e3]))
    checks.append(("C 几何填充（a=5mm）0.1–0.2", 0.1 < eta < 0.2, [eta]))
    checks.append(("D eta=0.8 对应管径 3.5–5 mm", 3.5 < 2 * a_need * 1e3 < 5.0,
                   [2 * a_need * 1e3]))
    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("g1g2", g1g2, "w0_mm", w0 * 1e3, "eta", eta,
          "d_need_mm", 2 * a_need * 1e3, "F", fc)
    print("saved", OUT)


if __name__ == "__main__":
    main()
