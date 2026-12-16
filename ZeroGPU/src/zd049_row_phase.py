#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd049_row_phase.py — 行级相身份 + 第一批重算。

3DSC 同一式有多行（不同空间群/晶格/Tc）。本脚本按
  (空间群一致) 且 (V/atom 比在 0.85–1.15)
把 JARVIS 结构与 3DSC 行配对，取匹配行的 Tc 中位作实测值；
无匹配行时退回式级中位并标 flag。

输出 `ZeroGPU/results/zd049_row_phase.json`。
"""
from __future__ import annotations

import csv
import glob
import json
import os
import re
import statistics
from collections import Counter

import sys

import numpy as np
import spglib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from zd039_window_ad import tc_ad  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd049_row_phase.json")

SYMS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
        "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
        "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
        "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl "
        "Mc Lv Ts Og").split()
Z = {s: i + 1 for i, s in enumerate(SYMS)}


def comp(f):
    if not f:
        return None
    toks = re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", f)
    d = {}
    for el, n in toks:
        if not el:
            continue
        d[el] = d.get(el, 0.0) + (float(n) if n else 1.0)
    return "".join("%s%.1f" % (k, d[k]) for k in sorted(d)) if d else None


def norm_sg(s):
    return re.sub(r"[\s_]+", "", s or "").lower()


def sg_of(j):
    at = j.get("atoms")
    if not isinstance(at, dict) or "lattice_mat" not in at or "coords" not in at:
        return None
    lat = np.array(at["lattice_mat"], dtype=float)
    cart = np.array(at["coords"], dtype=float)
    try:
        nums = [Z[e] for e in at["elements"]]
    except KeyError:
        return None
    ds = spglib.get_symmetry_dataset((lat, cart @ np.linalg.inv(lat), nums), symprec=0.01)
    return None if ds is None else ds.international


def main() -> None:
    pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
    jar_tab = {r["jid"]: r for r in csv.DictReader(open(os.path.join(ZERO, "_staging/批量Tc_全表.csv")))}
    jstruct = {r["jid"]: r for r in json.load(open(os.path.join(
        ZERO, "_staging/材料库/jarvis_epc_data_figshare_1058.json")))}
    me = {r["jid"]: r for r in json.load(open(os.path.join(
        os.path.dirname(ZERO), "Zero261117", "data", "eliashberg_full.json")))["rows"]}

    rows = []
    for f in glob.glob(os.path.join(os.path.dirname(ZERO), "Zero261117", "data",
                                    "external", "3dsc_*.csv")):
        rows += list(csv.DictReader(open(f)))
    by = {}
    for r in rows:
        c = comp(r.get("formula_sc"))
        if not c:
            continue
        try:
            v = float(r["cell_volume_2"]) / float(r["nsites_2"])
            tc = float(r["tc"])
        except (KeyError, ValueError, ZeroDivisionError):
            continue
        by.setdefault(c, []).append({"sg": r.get("spacegroup_2"), "v": v, "tc": tc})

    recs = []
    for p in pairs:
        j = jstruct.get(p["jid"])
        if not j:
            continue
        sgj = sg_of(j)
        try:
            vj = float(jar_tab.get(p["jid"], {}).get("V_atom", "nan"))
        except ValueError:
            vj = float("nan")
        c = comp(p["formula"])
        cand = by.get(c, [])
        m = me.get(p["jid"])
        rows_sg = [x for x in cand if sgj and norm_sg(x["sg"]) == norm_sg(sgj)
                   and np.isfinite(vj) and 0.85 <= x["v"] / vj <= 1.15]
        rows_v = [x for x in cand if np.isfinite(vj) and 0.85 <= x["v"] / vj <= 1.15]
        if rows_sg:
            mode, tc = "row_sg_v", statistics.median(x["tc"] for x in rows_sg)
        elif rows_v:
            mode, tc = "row_v_only", statistics.median(x["tc"] for x in rows_v)
        else:
            mode, tc = "formula_median", p["Tc_exp"]
        recs.append({"formula": p["formula"], "jid": p["jid"], "lam": p["lam"],
                     "sg_jarvis": sgj, "n_rows": len(cand),
                     "n_sg_v": len(rows_sg), "n_v": len(rows_v), "mode": mode,
                     "Tc_exp_pair": p["Tc_exp"], "Tc_exp_row": tc,
                     "Tc_ad": p["Tc_db"], "Tc_me": m["Tc_full"] if m else None})

    for r in recs:
        r["ratio_me"] = (r["Tc_me"] / r["Tc_exp_row"]) if r["Tc_me"] and r["Tc_exp_row"] > 0 else None
        r["ratio_ad"] = (r["Tc_ad"] / r["Tc_exp_row"]) if r["Tc_ad"] and r["Tc_exp_row"] > 0 else None

    def st(name, pred):
        s = [r for r in recs if pred(r)]
        rs = [r["ratio_me"] for r in s if r["ratio_me"] and r["ratio_me"] > 0]
        ad = [r["ratio_ad"] for r in s if r["ratio_ad"] and r["ratio_ad"] > 0]
        return {"name": name, "n": len(s), "me_n": len(rs),
                "median_me": round(statistics.median(rs), 3) if rs else None,
                "in52_me": round(sum(1 for x in rs if .5 <= x <= 2) / len(rs), 3) if rs else None,
                "median_ad": round(statistics.median(ad), 3) if ad else None,
                "in52_ad": round(sum(1 for x in ad if .5 <= x <= 2) / len(ad), 3) if ad else None}

    modes = Counter(r["mode"] for r in recs)

    mu_sens = {}
    for ms in (0.08, 0.10, 0.12, 0.15):
        rs = []
        for p in pairs:
            t = tc_ad(p["lam"], p["wlog"], ms, 1.17)
            if np.isfinite(t) and p["Tc_exp"] > 0:
                rs.append(t / p["Tc_exp"])
        mu_sens[str(ms)] = {"n": len(rs), "median": round(statistics.median(rs), 3),
                            "in_0.5_2": round(sum(1 for x in rs if .5 <= x <= 2) / len(rs), 3)}
    strong = {}
    for name, lam, w, te in (("Nb3Sn", 2.8937, 34.6964, 17.866),
                              ("B2Mg", 0.6953, 846.3383, 38.55),
                              ("NNb", 3.3751, 62.1901, 15.0)):
        strong[name] = {str(ms): round(tc_ad(lam, w, ms, 1.17), 2)
                        for ms in (0.08, 0.10, 0.12, 0.15)}

    out = {
        "meta": {"n_pairs": len(recs), "modes": dict(modes),
                 "criteria": "sg equal + V/atom ratio in [0.85,1.15]; fallback row_v_only/formula_median"},
        "mu_sensitivity": mu_sens, "strong_mu": strong,
        "subsets": [st("row_sg_v", lambda r: r["mode"] == "row_sg_v"),
                    st("row_sg_v+ME", lambda r: r["mode"] == "row_sg_v" and r["Tc_me"]),
                    st("row_or_v", lambda r: r["mode"].startswith("row")),
                    st("all", lambda r: True)],
        "worst": sorted([{"f": r["formula"], "mode": r["mode"], "lam": r["lam"],
                          "Tc_exp": r["Tc_exp_row"], "Tc_me": r["Tc_me"],
                          "ratio": r["ratio_me"]} for r in recs if r["ratio_me"]],
                        key=lambda x: -abs(np.log(max(x["ratio"], 1e-9))))[:12],
        "no_row": [{"f": r["formula"], "mode": r["mode"], "n_rows": r["n_rows"]}
                   for r in recs if r["mode"] == "formula_median"],
    }
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
