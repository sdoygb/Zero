#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd048_tc_gap.py — Tc 计算-实测差异的根源诊断与第一批重算。

三件事：
  1. 相身份：JARVIS 结构用 spglib 取空间群，与 3DSC 的 spacegroup 比；
  2. 公式：AD（Tc_db）与精确 ME（eliashberg_full 的 Tc_full）比；
  3. 第一批（74 对）重算：ME+相身份子集的比值、[0.5,2]、top-k。

输出 `ZeroGPU/results/zd048_tc_gap.json`。
"""
from __future__ import annotations

import csv
import glob
import json
import math
import os
import re
import statistics
from collections import Counter

import numpy as np

try:
    import spglib
except ImportError:  # pragma: no cover
    spglib = None

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd048_tc_gap.json")

SYMS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
        "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
        "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
        "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl "
        "Mc Lv Ts Og").split()
Z = {s: i + 1 for i, s in enumerate(SYMS)}


def comp(f: str):
    if not f:
        return None
    toks = re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", f)
    d = {}
    for el, n in toks:
        if not el:
            continue
        d[el] = d.get(el, 0.0) + (float(n) if n else 1.0)
    return "".join("%s%.1f" % (k, d[k]) for k in sorted(d)) if d else None


def norm_sg(s: str) -> str:
    return re.sub(r"[\s_]+", "", s or "").lower()


def sg_of(j: dict):
    at = j.get("atoms")
    if not isinstance(at, dict) or "lattice_mat" not in at or "coords" not in at:
        return None
    lat = np.array(at["lattice_mat"], dtype=float)
    cart = np.array(at["coords"], dtype=float)
    els = at["elements"]
    try:
        nums = [Z[e] for e in els]
    except KeyError:
        return None
    frac = cart @ np.linalg.inv(lat)
    ds = spglib.get_symmetry_dataset((lat, frac, nums), symprec=0.01)
    if ds is None:
        return None
    try:
        return ds.international
    except AttributeError:
        return ds["international"]


def stats(xs):
    xs = sorted(x for x in xs if x and x > 0)
    n = len(xs)
    return {"n": n, "median": round(statistics.median(xs), 3),
            "in_0.5_2": round(sum(1 for x in xs if 0.5 <= x <= 2.0) / n, 3)}


def main() -> None:
    pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
    jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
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
        if c:
            by.setdefault(c, []).append(r.get("spacegroup_2"))

    recs = []
    for p in pairs:
        j = jarvis.get(p["jid"])
        c = comp(p["formula"])
        if not j or not c:
            continue
        sgj = sg_of(j)
        c3 = Counter(by.get(c, [])).most_common(1)[0][0] if by.get(c) else None
        match = None if not (sgj and c3) else (norm_sg(sgj) == norm_sg(c3))
        m = me.get(p["jid"])
        recs.append({
            "formula": p["formula"], "jid": p["jid"], "lam": p["lam"],
            "wlog": p["wlog"], "Tc_exp": p["Tc_exp"], "Tc_ad": p["Tc_db"],
            "Tc_me": m["Tc_full"] if m else None,
            "sg_jarvis": sgj, "sg_3dsc": c3, "phase_match": match,
            "stability": j.get("stability"),
        })

    for r in recs:
        r["ratio_me"] = (r["Tc_me"] / r["Tc_exp"]) if r["Tc_me"] and r["Tc_exp"] > 0 else None
        r["ratio_ad"] = (r["Tc_ad"] / r["Tc_exp"]) if r["Tc_ad"] and r["Tc_exp"] > 0 else None

    def subset(name, pred):
        s = [r for r in recs if pred(r)]
        return {"name": name, "n": len(s),
                "phase_match": sum(1 for r in s if r["phase_match"] is True),
                "phase_mismatch": sum(1 for r in s if r["phase_match"] is False),
                "me_n": sum(1 for r in s if r["Tc_me"] is not None),
                "ratio_me": stats([r["ratio_me"] for r in s]),
                "ratio_ad": stats([r["ratio_ad"] for r in s])}

    # top-k：ME 覆盖的 672 条按 Tc_full 排序，命中 = 74 对里 Tc_exp>=10
    me_rows = [r for r in me.values() if r.get("Tc_full")]
    me_rows.sort(key=lambda r: -r["Tc_full"])
    pmap = {p["jid"]: p for p in pairs}
    topk = {}
    for k in (10, 20, 50):
        hits = [r for r in me_rows[:k] if r["jid"] in pmap and pmap[r["jid"]]["Tc_exp"] >= 10]
        topk[str(k)] = {"hits": len(hits),
                        "formulas": [pmap[r["jid"]]["formula"] for r in hits]}

    out = {
        "meta": {"n_pairs": len(recs), "n_me": sum(1 for r in recs if r["Tc_me"]),
                 "spglib": spglib.__version__ if spglib else None,
                 "symprec": 0.01, "note": "3DSC spacegroup 取式的最常见值；行级配对是下一步"},
        "subsets": [subset("all", lambda r: True),
                    subset("phase_match", lambda r: r["phase_match"] is True),
                    subset("phase_match+ME", lambda r: r["phase_match"] is True and r["Tc_me"])],
        "topk_me": topk,
        "mismatch": [{"formula": r["formula"], "sg_jarvis": r["sg_jarvis"],
                      "sg_3dsc": r["sg_3dsc"], "Tc_exp": r["Tc_exp"],
                      "Tc_ad": r["Tc_ad"], "Tc_me": r["Tc_me"]}
                     for r in recs if r["phase_match"] is False],
        "me_outliers": sorted([{"formula": r["formula"], "lam": r["lam"],
                                "Tc_exp": r["Tc_exp"], "Tc_me": r["Tc_me"],
                                "ratio": r["ratio_me"], "stability": r["stability"]}
                               for r in recs if r["ratio_me"]],
                              key=lambda x: -x["ratio"])[:8],
    }
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
