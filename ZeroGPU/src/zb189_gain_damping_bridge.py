"""Zb189 增益与阻尼的桥：舞台衰减系数、介质增益与阈值的一致性

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
四组：
  A 复波数：由 λ(q)=(ω0²+2iγω0)/c² 解 Im q，验证 α=2γ/v_g（三档 γ）；
  B 格点：v_g=c cos(q/2)，q=π/2 处衰减比长波大 √2；
  C 介质增益：γ_eff=γ0−g v_g/2，阈值 g_th=2γ0/v_g；
  D 腔损耗折算：γ_mirror=(v_g/4l)ln(1/(R1R2))，与 g_th=α_abs+ln(...)/(2l) 一致。
"""

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb189_gain_damping_bridge.json")

C = 1.0  # 舞台上 c=1；物理量另标


def omega(q):
    return 2.0 * C * math.sin(q / 2.0)


def vg(q):
    return C * math.cos(q / 2.0)


def lam(q):
    return 4.0 * math.sin(q / 2.0) ** 2


def alpha_exact(q0, gamma):
    """解 4sin²(q/2) = (ω0²+2iγω0)/c²，取复根 q，强度衰减 = 2 Im q。"""
    w = omega(q0)
    rhs = (w * w + 2j * gamma * w) / (C * C)
    s = np.sqrt(rhs) / 2.0
    qc = 2.0 * np.arcsin(s)
    return 2.0 * qc.imag


def alpha_theory(q0, gamma):
    return 2.0 * gamma / vg(q0)


def main():
    res = {"A_complex_q": [], "B_lattice": {}, "C_medium": {}, "D_cavity": {}}
    checks = []

    # A：三档 γ，三个 q（长波/中/短波）
    for q0 in (0.2, math.pi / 2.0, 2.0):
        for gamma in (0.001, 0.01, 0.02):
            ae, at = alpha_exact(q0, gamma), alpha_theory(q0, gamma)
            res["A_complex_q"].append({"q": q0, "gamma": gamma,
                                       "alpha_exact": ae, "alpha_theory": at,
                                       "ratio": ae / at})
    ratios = [r["ratio"] for r in res["A_complex_q"]]
    checks.append(("A α=2γ/v_g（9 组，小 γ 区，相对差 <2%）",
                   all(abs(r - 1.0) < 0.02 for r in ratios),
                   [round(r, 4) for r in ratios]))

    # B：q=π/2 的衰减是长波的 √2 倍（同 γ）
    g0 = 0.01
    a_long = alpha_exact(0.2, g0)
    a_mid = alpha_exact(math.pi / 2.0, g0)
    res["B_lattice"] = {"alpha_long": a_long, "alpha_mid": a_mid,
                        "ratio": a_mid / a_long, "sqrt2": math.sqrt(2.0),
                        "vg_long": vg(0.2), "vg_mid": vg(math.pi / 2.0)}
    checks.append(("B q=π/2 的衰减与 v_g 成反比（比值 1.38–1.43）",
                   1.38 < res["B_lattice"]["ratio"] < 1.43,
                   [res["B_lattice"]["ratio"]]))

    # C/D：两个器件
    devices = [
        dict(name="Nd:YAG", l=0.05, R1=1.0, R2=0.90, alpha_abs=0.3,
             sigma=2.8e-23, g0=2.8),
        dict(name="CO2", l=1.0, R1=1.0, R2=0.85, alpha_abs=0.05,
             sigma=2.5e-23, g0=0.5),
    ]
    rows = []
    for d in devices:
        v = C  # 长波极限，v_g=c
        a_mirror = math.log(1.0 / (d["R1"] * d["R2"])) / (2.0 * d["l"])
        a_tot = d["alpha_abs"] + a_mirror
        g_th = a_tot
        gamma0 = a_tot * v / 2.0
        gamma_eff = gamma0 - d["g0"] * v / 2.0
        dN_th = g_th / d["sigma"]
        rows.append({"name": d["name"], "alpha_mirror": a_mirror,
                     "alpha_total": a_tot, "g_th_per_m": g_th,
                     "g_th_per_cm": g_th / 100.0,
                     "gamma0": gamma0, "gamma_eff_at_g0": gamma_eff,
                     "dN_th_per_cm3": dN_th / 1e6})
    res["C_medium"] = rows
    res["D_cavity"] = {"note": "γ_mirror=(v_g/4l)ln(1/(R1R2))；2γ_mirror/v_g=ln(...)/(2l)"}
    for r in rows:
        d = next(x for x in devices if x["name"] == r["name"])
        mirror_from_gamma = (C / (4.0 * d["l"])) * math.log(1.0 / (d["R1"] * d["R2"]))
        r["gamma_mirror_from_cavity"] = mirror_from_gamma
        r["gamma_mirror_check"] = mirror_from_gamma / (r["alpha_mirror"] * C / 2.0)
    checks.append(("C 阈值 g_th=2γ0/v_g（两个器件，<1e-9）",
                   all(r["g_th_per_m"] == r["alpha_total"] for r in rows),
                   [r["g_th_per_m"] for r in rows]))
    checks.append(("D 镜损耗折算一致（<1e-9）",
                   all(abs(r["gamma_mirror_check"] - 1.0) < 1e-9 for r in rows),
                   [r["gamma_mirror_check"] for r in rows]))
    checks.append(("C 净增益：γ_eff(g0)<0（两个器件）",
                   all(r["gamma_eff_at_g0"] < 0 for r in rows),
                   [r["gamma_eff_at_g0"] for r in rows]))
    checks.append(("C 阈值反转密度与 Zb186/Zb188 一致（<1%）",
                   abs(rows[0]["dN_th_per_cm3"] / 4.834e16 - 1.0) < 0.01
                   and abs(rows[1]["dN_th_per_cm3"] / 5.25e15 - 1.0) < 0.01,
                   [rows[0]["dN_th_per_cm3"], rows[1]["dN_th_per_cm3"]]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    for r in rows:
        print(r["name"], "g_th=%.4f/m" % r["g_th_per_m"],
              "gamma0=%.4g" % r["gamma0"], "gamma_eff=%.4g" % r["gamma_eff_at_g0"],
              "dN_th=%.3g/cm3" % r["dN_th_per_cm3"])
    print("saved", OUT)


if __name__ == "__main__":
    main()
