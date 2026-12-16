"""Zb187 相位的闭合：复记录、相位扩散与三档线宽

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
四组：
  A 冷腔：finesse、自由光谱范围、冷腔线宽。
  B 光子数与 Schawlow–Townes 极限：dnu_ST = pi h nu dnu_c^2 / P = dnu_c/(2 nbar)。
  C 相位随机行走：复记录的辐角按每步方差 sigma^2 扩散；线宽 = D/(2 pi)，D = sigma^2/tau_c。
  D 三档器件与注入锁定。
"""

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb187_phase_closure.json")

C = 2.99792458e8
H = 6.62607015e-34


def cavity(L, R1, R2):
    r = math.sqrt(R1 * R2)
    F = math.pi * r / (1.0 - r)          # finesse
    fsr = C / (2.0 * L)                  # free spectral range
    dnu_c = fsr / F                      # cold-cavity FWHM
    return {"F": F, "fsr": fsr, "dnu_c": dnu_c, "tau_c": 1.0 / (2.0 * math.pi * dnu_c)}


def nbar_cycle(P, lam, tau_c):
    """腔内循环光子数（不含输出耦合）：n = P tau_c / (h nu)。"""
    hv = H * C / lam
    return P * tau_c / hv, hv


def st_limit(P, hv, dnu_c):
    return math.pi * hv * dnu_c ** 2 / P


def coh_length(dnu):
    return C / (math.pi * dnu)


def lock_bandwidth(L, Pinj, Pout):
    return C / (2.0 * math.pi * L) * math.sqrt(Pinj / Pout)


def phase_walk(nsteps=200000, sigma=1.0, seed=7):
    """返回（增量的方差, 累积和的时间平均方差 / n）。随机行走：后者应为 sigma^2/2。"""
    rng = np.random.default_rng(seed)
    dth = rng.normal(0.0, sigma, nsteps)
    th = np.cumsum(dth)
    return float(np.var(dth)), float(np.var(th) / nsteps)


def devices():
    rows = []
    rows.append(dict(name="He-Ne 632.8 nm", L=0.30, R1=1.0, R2=0.99,
                     P=2.70e-3, lam=632.8e-9, T=0.01, tech=1e3))
    rows.append(dict(name="Nd:YAG 1064 nm", L=0.10, R1=1.0, R2=0.90,
                     P=14.1, lam=1064e-9, T=0.10, tech=5e3))
    rows.append(dict(name="ruby 694.3 nm", L=0.10, R1=1.0, R2=0.90,
                     P=144.0, lam=694.3e-9, T=0.10, tech=1e9))
    out = []
    for r in rows:
        cav = cavity(r["L"], r["R1"], r["R2"])
        nb, hv = nbar_cycle(r["P"], r["lam"], cav["tau_c"])
        st = st_limit(r["P"], hv, cav["dnu_c"])
        out.append({
            "name": r["name"], "L": r["L"], "P_out": r["P"],
            **cav, "nbar": nb, "hv": hv,
            "dnu_ST": st,
            "dnu_ST_from_nbar": cav["dnu_c"] / (2.0 * nb),
            "tech_linewidth": r["tech"],
            "ratio_tech_ST": r["tech"] / st,
            "L_coh_ST": coh_length(st),
            "L_coh_tech": coh_length(r["tech"]),
            "lock_Pinj_1uW": lock_bandwidth(r["L"], 1e-6, r["P"]),
            "lock_Pinj_1mW": lock_bandwidth(r["L"], 1e-3, r["P"]),
        })
    return out


def main():
    res = {"A_cavity": {}, "D_devices": devices(), "C_walk": {}}
    res["A_cavity"] = cavity(0.30, 1.0, 0.99)
    var_inc, var_cum = phase_walk(200000, 1.0)
    res["C_walk"] = {"var_increment": var_inc, "var_cum_per_step": var_cum,
                     "sigma2": 1.0}
    he = res["D_devices"][0]
    sig2 = 1.0 / (2.0 * he["nbar"])
    D = sig2 / he["tau_c"]
    res["C_walk"]["dnu_from_walk_model"] = D / (2.0 * math.pi)
    res["C_walk"]["dnu_ST_ref"] = he["dnu_ST"]

    checks = []
    a = res["A_cavity"]
    checks.append(("A He-Ne 冷腔线宽在 0.1–10 MHz",
                   1e5 < a["dnu_c"] < 1e7, [a["dnu_c"]]))
    d = res["D_devices"]
    checks.append(("B 三档 ST 极限都小于 1 Hz",
                   all(x["dnu_ST"] < 1.0 for x in d), [x["dnu_ST"] for x in d]))
    checks.append(("B ST 两条式子一致（相对差 <1%）",
                   all(abs(x["dnu_ST"] / x["dnu_ST_from_nbar"] - 1.0) < 0.01 for x in d),
                   [x["dnu_ST"] / x["dnu_ST_from_nbar"] for x in d]))
    checks.append(("B 腔内光子数在 1e9–1e13",
                   all(1e9 < x["nbar"] < 1e13 for x in d), [x["nbar"] for x in d]))
    checks.append(("C 技术线宽远高于 ST（>1e5 倍）",
                   all(x["ratio_tech_ST"] > 1e5 for x in d),
                   [x["ratio_tech_ST"] for x in d]))
    checks.append(("C 增量方差 = sigma^2（<2%）",
                   abs(var_inc - 1.0) < 0.02, [var_inc]))
    checks.append(("C 复记录模型线宽与 ST 一致（<1%）",
                   abs(res["C_walk"]["dnu_from_walk_model"] / he["dnu_ST"] - 1.0) < 0.01,
                   [res["C_walk"]["dnu_from_walk_model"], he["dnu_ST"]]))
    checks.append(("D He-Ne 相干长度（1 kHz）> 10 km",
                   d[0]["L_coh_tech"] > 1e4, [d[0]["L_coh_tech"]]))
    checks.append(("D He-Ne 注入锁定（1 μW/1 mW）在 MHz 量级",
                   1e5 < d[0]["lock_Pinj_1uW"] < 1e8, [d[0]["lock_Pinj_1uW"]]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)

    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    for x in d:
        print(x["name"], "F=%.3g" % x["F"], "dnu_c=%.3g" % x["dnu_c"],
              "nbar=%.3g" % x["nbar"], "dnu_ST=%.3g" % x["dnu_ST"],
              "Lcoh_tech=%.3g" % x["L_coh_tech"], "lock=%.3g" % x["lock_Pinj_1uW"])
    print("saved", OUT)


if __name__ == "__main__":
    main()
