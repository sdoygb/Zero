#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""zd052_lattice_phase.py — 晶格级相身份：标准胞长度匹配，替代 V/atom 单判据。

上一轮行级匹配用 V/atom 0.85–1.15，$\mathrm{OTi}$ 的立方 $Pm\bar3m$
（$a=4.036$）与 3DSC 六方 $P\bar62m$（$2.882,5.019$）被误配。本脚本用
spglib 标准胞（conventional）的三条长度（排序后 5% 容差）＋空间群，
重新配对行级实测 $T_c$，重算第一批。
"""
from __future__ import annotations

import csv
import glob
import json
import os
import re
import statistics
from collections import Counter

import numpy as np
import spglib

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd052_lattice_phase.json")
CSV_OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd052_lattice_phase.csv")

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


def cell_of(j):
    at = j.get("atoms")
    if not isinstance(at, dict) or "lattice_mat" not in at or "coords" not in at:
        return None
    lat = np.array(at["lattice_mat"], dtype=float)
    cart = np.array(at["coords"], dtype=float)
    nums = [Z[e] for e in at["elements"]]
    cell = (lat, cart @ np.linalg.inv(lat), nums)
    ds = spglib.get_symmetry_dataset(cell, symprec=0.01)
    if ds is None:
        return None
    std = spglib.standardize_cell(cell, to_primitive=False, no_idealize=False, symprec=0.01)
    if std is None:
        return None
    lengths = np.linalg.norm(np.array(std[0]), axis=1)
    return ds.international, np.sort(lengths)


def match(a, b, tol=0.05):
    return all(abs(x - y) / max(x, y, 1e-9) <= tol for x, y in zip(a, b))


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
        if not c:
            continue
        try:
            abc = np.sort([float(r["lata_2"]), float(r["latb_2"]), float(r["latc_2"])])
            tc = float(r["tc"])
        except (KeyError, ValueError):
            continue
        by.setdefault(c, []).append({"sg": r.get("spacegroup_2"), "abc": abc, "tc": tc})

    recs = []
    for p in pairs:
        cell = cell_of(jarvis.get(p["jid"], {})) if p["jid"] in jarvis else None
        cand = by.get(comp(p["formula"]), [])
        n_sg = n_lat = 0
        m = []
        if cell:
            sgj, abcj = cell
            for x in cand:
                if norm_sg(x["sg"]) != norm_sg(sgj):
                    continue
                n_sg += 1
                if match(abcj, x["abc"]):
                    n_lat += 1
                    m.append(x["tc"])
        if m:
            mode, tc = "sg_lat", statistics.median(m)
        elif n_sg:
            mode, tc = "sg_only", None
        elif cand:
            mode, tc = "formula_median", p["Tc_exp"]
        else:
            mode, tc = "no_row", p["Tc_exp"]
        mm = me.get(p["jid"])
        recs.append({"formula": p["formula"], "jid": p["jid"], "lam": p["lam"],
                     "Tc_exp_pair": p["Tc_exp"], "Tc_exp_row": tc, "mode": mode,
                     "n_sg": n_sg, "n_lat": n_lat,
                     "Tc_ad": p["Tc_db"], "Tc_me": mm["Tc_full"] if mm else None})

    for r in recs:
        r["ratio"] = (r["Tc_me"] / r["Tc_exp_row"]) if (r["Tc_me"] and r["Tc_exp_row"] and r["Tc_exp_row"] > 0) else None
        r["ratio_ad"] = (r["Tc_ad"] / r["Tc_exp_row"]) if (r["Tc_ad"] and r["Tc_exp_row"] and r["Tc_exp_row"] > 0) else None

    def st(name, pred):
        s = [r for r in recs if pred(r)]
        v = [r["ratio"] for r in s if r["ratio"] and r["ratio"] > 0]
        a = [r["ratio_ad"] for r in s if r["ratio_ad"] and r["ratio_ad"] > 0]
        return {"name": name, "n": len(s), "me_n": len(v),
                "median": round(statistics.median(v), 3) if v else None,
                "in52": round(sum(1 for x in v if .5 <= x <= 2) / len(v), 3) if v else None,
                "ad_median": round(statistics.median(a), 3) if a else None,
                "ad_in52": round(sum(1 for x in a if .5 <= x <= 2) / len(a), 3) if a else None}

    modes = Counter(r["mode"] for r in recs)
    dropped = [{"f": r["formula"], "mode": r["mode"], "n_sg": r["n_sg"], "n_lat": r["n_lat"]}
               for r in recs if r["mode"] == "sg_only"]
    out = {"meta": {"n_pairs": len(recs), "modes": dict(modes),
                    "criteria": "space group equal + standardized-cell sorted lengths within 5%"},
           "subsets": [st("sg_lat+ME", lambda r: r["mode"] == "sg_lat"),
                       st("sg_lat_or_formula", lambda r: r["mode"] in ("sg_lat", "formula_median")),
                       st("all", lambda r: True)],
           "sg_only": dropped,
           "records": [{k: r[k] for k in ("formula", "mode", "Tc_exp_row", "Tc_exp_pair",
                                          "Tc_me", "ratio", "lam")} for r in recs]}
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    with open(CSV_OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(recs[0]))
        w.writeheader()
        w.writerows(recs)
    print(json.dumps({k: out[k] for k in ("meta", "subsets")}, ensure_ascii=False, indent=1))
    print("sg_only:", [(x["f"], x["n_sg"]) for x in dropped])
    print("saved", OUT, CSV_OUT)


if __name__ == "__main__":
    main()
