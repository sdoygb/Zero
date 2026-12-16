#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zb072_tc_chain_fix.py —— 用修正后的 μ(ē²)（精确费米面平均，N(0)=2c_N=0.2854）
重算 Zb072 §11 的端到端与实测对表数字。

输出：ZeroGPU/results/zb072_tc_chain_fix.json
"""
from __future__ import annotations

import json
import math
import os
from collections import defaultdict

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "ZeroGPU", "results")
MU_JSON = os.path.join(RES, "zb072_mu_fermi_average.json")
OUT = os.path.join(RES, "zb072_tc_chain_fix.json")
JARVIS_CANDS = [os.path.join(ROOT, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json"),
                "/Users/oygb/Downloads/Zero-Supercon/data/jarvis_supercon.json"]
PAIRS = os.path.join(ROOT, "_staging", "实验Tc_匹配.json")

A_BOHR = 0.529177210903
AK_F = (3.0 * math.pi ** 2) ** (1.0 / 3.0)
ME = 1822.888486
E2_EVA = 14.399645  # e^2 in eV*A = 4*pi*alpha*hbar*c ~ 14.4

ATOMIC_MASS = {
    "H": 1.008, "He": 4.0026, "Li": 6.94, "Be": 9.0122, "B": 10.81, "C": 12.011, "N": 14.007,
    "O": 15.999, "F": 18.998, "Ne": 20.18, "Na": 22.99, "Mg": 24.305, "Al": 26.982, "Si": 28.085,
    "P": 30.974, "S": 32.06, "Cl": 35.45, "Ar": 39.948, "K": 39.098, "Ca": 40.078, "Sc": 44.956,
    "Ti": 47.867, "V": 50.942, "Cr": 51.996, "Mn": 54.938, "Fe": 55.845, "Co": 58.933, "Ni": 58.693,
    "Cu": 63.546, "Zn": 65.38, "Ga": 69.723, "Ge": 72.63, "As": 74.922, "Se": 78.971, "Br": 79.904,
    "Kr": 83.798, "Rb": 85.468, "Sr": 87.62, "Y": 88.906, "Zr": 91.224, "Nb": 92.906, "Mo": 95.95,
    "Tc": 98.0, "Ru": 101.07, "Rh": 102.91, "Pd": 106.42, "Ag": 107.87, "Cd": 112.41, "In": 114.82,
    "Sn": 118.71, "Sb": 121.76, "Te": 127.6, "I": 126.9, "Xe": 131.29, "Cs": 132.91, "Ba": 137.33,
    "La": 138.91, "Ce": 140.12, "Pr": 140.91, "Nd": 144.24, "Sm": 150.36, "Eu": 151.96, "Gd": 157.25,
    "Tb": 158.93, "Dy": 162.5, "Ho": 164.93, "Er": 167.26, "Tm": 168.93, "Yb": 173.05, "Lu": 174.97,
    "Hf": 178.49, "Ta": 180.95, "W": 183.84, "Re": 186.21, "Os": 190.23, "Ir": 192.22, "Pt": 195.08,
    "Au": 196.97, "Hg": 200.59, "Tl": 204.38, "Pb": 207.2, "Bi": 208.98, "Po": 209.0, "At": 210.0,
    "Rn": 222.0, "Fr": 223.0, "Ra": 226.0, "Ac": 227.0, "Th": 232.04, "Pa": 231.04, "U": 238.03,
    "Np": 237.0, "Pu": 244.0, "Am": 243.0, "Cm": 247.0,
}

mu_data = json.load(open(MU_JSON, encoding="utf-8"))
_x = np.array(mu_data["mu_dense_x"], float)
_mu = np.array(mu_data["mu_dense"], float)


def mu_of_e2(e2: float) -> float:
    if e2 <= 0:
        return 0.0
    return float(math.exp(np.interp(math.log(e2), np.log(_x), np.log(_mu))))


def e2hat(a: float) -> float:
    return 2.0 * (a / A_BOHR) / (AK_F ** 2)


def chain_new(a, M_amu, lam, wl, w2=None):
    e2 = e2hat(a)
    mu = mu_of_e2(e2)
    lnL = math.log(AK_F * math.sqrt(M_amu * ME / 2.0))
    ms = mu / (1.0 + mu * lnL)
    den = lam - ms * (1.0 + 0.62 * lam)
    if den <= 0:
        return float("nan"), mu, ms, lnL, e2
    tc = wl / 1.2 * math.exp(-1.04 * (1.0 + lam) / den)
    if w2 is not None and math.isfinite(w2) and w2 > 0:
        D1 = 2.46 * (1.0 + 3.8 * ms)
        D2 = 1.82 * (1.0 + 6.3 * ms) * w2 / wl
        f1 = (1.0 + (lam / D1) ** 1.5) ** (1.0 / 3.0)
        f2 = 1.0 + (w2 / wl - 1.0) * lam * lam / (lam * lam + D2 * D2)
        tc *= f1 * f2
    return tc, mu, ms, lnL, e2


def stat(pred, target):
    p = np.array(pred, float)
    t = np.array(target, float)
    m = np.isfinite(p) & np.isfinite(t) & (p > 0) & (t > 0)
    r = p[m] / t[m]
    return {
        "n": int(m.sum()),
        "median": round(float(np.median(r)), 4),
        "q25": round(float(np.percentile(r, 25)), 4),
        "q75": round(float(np.percentile(r, 75)), 4),
        "within_0.5_2": round(float(np.mean((r > 0.5) & (r < 2.0))), 4),
        "within_0.8_1.25": round(float(np.mean((r > 0.8) & (r < 1.25))), 4),
        "corr_ln": round(float(np.corrcoef(np.log(p[m]), np.log(t[m]))[0, 1]), 4),
    }


def main():
    jp = next(p for p in JARVIS_CANDS if os.path.exists(p))
    recs = json.load(open(jp, encoding="utf-8"))
    by_jid = {r["jid"]: r for r in recs}

    # ---- 845 端到端 ----
    eff = []
    for r in recs:
        els = (r.get("atoms") or {}).get("elements") or []
        if not els or any(e not in ATOMIC_MASS for e in els):
            continue
        a = float(np.mean(r["atoms"]["abc"]))
        M = float(np.mean([ATOMIC_MASS[e] for e in els]))
        tc, mu, ms, lnL, e2 = chain_new(a, M, float(r["lamb"]), float(r["wlog"]))
        eff.append(dict(jid=r["jid"], lam=float(r["lamb"]), wlog=float(r["wlog"]), Tc_db=float(r["Tc"]),
                        Tc_new=tc, mu=mu, mu_star=ms, lnL=lnL, e2=e2))
    sel = [x for x in eff if x["Tc_db"] > 0.05 and x["lam"] > 0.02]
    ms_arr = np.array([x["mu_star"] for x in sel])
    by_band = []
    for lo, hi in [(0.02, 0.4), (0.4, 0.7), (0.7, 1.0), (1.0, 1.5), (1.5, 3.0), (3.0, 20.0)]:
        sub = [x for x in sel if lo <= x["lam"] < hi]
        if sub:
            by_band.append({"band": [lo, hi], "n": len(sub),
                            "median_ratio": round(float(np.median([x["Tc_new"] / x["Tc_db"] for x in sub])), 4)})

    # ---- 74 条实测 ----
    pairs = json.load(open(PAIRS, encoding="utf-8"))["pairs"]
    p74 = []
    for x in pairs:
        r = by_jid.get(x["jid"])
        if not r:
            continue
        els = r["atoms"]["elements"]
        a = float(np.mean(r["atoms"]["abc"]))
        M = float(np.mean([ATOMIC_MASS[e] for e in els]))
        tc, mu, ms, lnL, e2 = chain_new(a, M, x["lam"], x["wlog"])
        p74.append(dict(jid=x["jid"], formula=x["formula"], Tc_exp=x["Tc_exp"], Tc_db=x["Tc_db"],
                        Tc_new=tc, mu=mu, mu_star=ms, lnL=lnL, e2=e2))
    p74_good = [x for x in p74 if math.isfinite(x["Tc_new"]) and x["Tc_new"] > 0 and x["Tc_exp"] > 0]
    ratios = np.array([x["Tc_new"] / x["Tc_exp"] for x in p74_good])
    outliers = [x for x in p74_good if abs(math.log(x["Tc_new"] / x["Tc_exp"])) > 2.0]
    keep = [x for x in p74_good if abs(math.log(x["Tc_new"] / x["Tc_exp"])) <= 2.0]
    ln_keep = float(np.corrcoef(np.log([x["Tc_new"] for x in keep]), np.log([x["Tc_exp"] for x in keep]))[0, 1]) if len(keep) > 2 else float("nan")
    ln_all = float(np.corrcoef(np.log([x["Tc_new"] for x in p74_good]), np.log([x["Tc_exp"] for x in p74_good]))[0, 1]) if len(p74_good) > 2 else float("nan")
    corr_new_db = float(np.corrcoef(np.log([x["Tc_new"] for x in p74_good]), np.log([x["Tc_db"] for x in p74_good]))[0, 1])

    # ---- 代表性材料 ----
    reps = {}
    for f, jid in [("B2Mg", "JVASP-19821"), ("Nb", "JVASP-15008"), ("Pb", None), ("La", None), ("Al", None),
                   ("ZrN", "JVASP-19679"), ("HfN", None), ("NbN", None)]:
        pass
    # 从 74 对里按化学式找最接近的
    rep_map = {"B2Mg": "B2Mg1", "Nb": "Nb1", "Pb": "Pb1", "La": "La1", "Al": "Al1",
               "ZrN": "N1Zr1", "HfN": "Hf1N1", "NbN": "N1Nb1"}
    for name, fml in rep_map.items():
        hits = [x for x in p74 if x["formula"] == fml]
        if hits:
            x = hits[0]
            reps[name] = {"formula": x["formula"], "Tc_exp": round(x["Tc_exp"], 2),
                          "Tc_new": round(x["Tc_new"], 2) if math.isfinite(x["Tc_new"]) else None,
                          "Tc_db": round(x["Tc_db"], 2)}

    # ---- 表：μ* 对 M 与 a ----
    def tc_of(a, M_mp, lam=1.0, wl=300.0):
        tc, mu, ms, lnL, e2 = chain_new(a, M_mp, lam, wl)
        return {"a": a, "M_mp": M_mp, "e2hat": round(e2, 4), "mu": round(mu, 4),
                "lnL": round(lnL, 4), "mu_star": round(ms, 4)}
    table_M = [tc_of(3.0, M) for M in (1, 10, 30, 50, 100, 150)]
    table_a = [tc_of(a, 1.0) for a in (2.0, 2.5, 3.0, 3.5, 4.0)]

    # ---- 命题 11.10 反解所需的 ē² 与 a·t ----
    req = []
    for L in (2.5, 4.6, 6.0):
        mu_req = 0.085 / (1.0 - 0.085 * L)
        # 反解 μ(ē²)=mu_req
        xs = np.array(mu_data["mu_dense_x"], float)
        ys = np.array(mu_data["mu_dense"], float)
        e2_sol = float(np.interp(mu_req, ys, xs))  # μ 单调增
        req.append({"lnL": L, "mu_req": round(mu_req, 4), "e2hat_req": round(e2_sol, 4),
                    "at_eVA": round(E2_EVA / e2_sol, 2)})

    out = {
        "effective_845": {
            "n": len(sel),
            "mu_star": {"median": round(float(np.median(ms_arr)), 4),
                        "IQR": [round(float(np.percentile(ms_arr, 25)), 4), round(float(np.percentile(ms_arr, 75)), 4)],
                        "min": round(float(ms_arr.min()), 4), "max": round(float(ms_arr.max()), 4)},
            "Tc_new_over_Tc_db": stat([x["Tc_new"] for x in sel], [x["Tc_db"] for x in sel]),
            "by_lambda": by_band,
        },
        "measured_74": {
            "n": len(p74_good),
            "Tc_new_over_Tc_exp": stat([x["Tc_new"] for x in p74_good], [x["Tc_exp"] for x in p74_good]),
            "corr_ln_new_vs_db": round(corr_new_db, 4),
            "n_outliers_ln2": len(outliers),
            "n_keep": len(keep),
            "median_ratio_keep": round(float(np.median([x["Tc_new"] / x["Tc_exp"] for x in keep])), 4) if keep else None,
            "corr_ln_keep": round(ln_keep, 4) if math.isfinite(ln_keep) else None,
            "mu_star_median": round(float(np.median([x["mu_star"] for x in p74_good])), 4),
            "representatives": reps,
        },
        "table_M_mp_a3": table_M,
        "table_a_Mmp": table_a,
        "prop_11_10_required": req,
        "constants": {"c_N": 0.1427, "N_total": 0.2854, "mu_1185": mu_data.get("mu_1185")},
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("effective_845",)}, ensure_ascii=False, indent=1))
    print("845 summary:", json.dumps(out["effective_845"], ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
