#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""phase_identity_jarvis.py — JARVIS 1058 条的结构相身份指纹。

输入：_staging/材料库/jarvis_epc_data_figshare_1058.json
      _staging/超导筛选_20261214/screen_results_fixed.csv
      _staging/实验Tc_匹配.json
输出：ZeroGPU/results/phase_identity_jarvis.json
      ZeroGPU/results/phase_identity_jarvis.csv
"""
from __future__ import annotations

import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from pymatgen.core import Structure, Lattice
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "_staging" / "材料库" / "jarvis_epc_data_figshare_1058.json"
SCREEN = ROOT / "_staging" / "超导筛选_20261214" / "screen_results_fixed.csv"
PAIRS = ROOT / "_staging" / "实验Tc_匹配.json"
OUT_JSON = ROOT / "ZeroGPU" / "results" / "phase_identity_jarvis.json"
OUT_CSV = ROOT / "ZeroGPU" / "results" / "phase_identity_jarvis.csv"


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def main():
    raw = json.load(open(RAW, encoding="utf-8"))
    rows = {r["jid"]: r for r in csv.DictReader(open(SCREEN, encoding="utf-8"))}
    pairs = {p["jid"]: float(p["Tc_exp"]) for p in json.load(open(PAIRS, encoding="utf-8"))["pairs"]
             if p.get("Tc_exp") is not None}
    recs = []
    for x in raw:
        jid = x["jid"]
        at = x["atoms"]
        lat = np.array(at["lattice_mat"], float)
        coords = np.array(at["coords"], float)
        els = at["elements"]
        try:
            st = Structure(Lattice(lat), els, coords,
                           coords_are_cartesian=bool(at.get("cartesian", True)), to_unit_cell=True)
            sa = SpacegroupAnalyzer(st, symprec=1e-3)
            sg = int(sa.get_space_group_number())
            sg_sym = sa.get_space_group_symbol()
            vol_atom = float(st.volume / len(st))
            dm = st.distance_matrix
            dm = dm[np.triu_indices(len(st), 1)]
            dm = dm[dm > 1e-6]
            nn = float(dm.min()) if dm.size else float("nan")
            formula = st.composition.reduced_formula
        except Exception as ex:
            sg = None
            sg_sym = f"ERR:{type(ex).__name__}"
            vol_atom = float("nan")
            nn = float("nan")
            formula = x.get("formula", jid)
        r = rows.get(jid, {})
        rec = {
            "jid": jid, "formula": formula, "sg": sg, "sg_symbol": sg_sym,
            "V_per_atom": vol_atom, "nearest_nn": nn, "n_atoms": len(els),
            "elements": "+".join(sorted(set(els))),
            "Tc_field_new": fnum(r.get("Tc_field_new")),
            "Tc_a2f_AD_new": fnum(r.get("Tc_a2f_AD_new")),
            "grade": r.get("grade", ""), "flags": r.get("flags", ""),
            "exp_tc": pairs.get(jid, fnum(r.get("exp_tc_median"))),
            "stable": x.get("stability") == "stable",
        }
        # 相指纹：空间群 + V/atom 取整到 0.5 Å^3（同相不同胞会近似一致）
        rec["phase_key"] = f"sg{sg}_v{round(vol_atom * 2) / 2:.1f}" if sg is not None and math.isfinite(vol_atom) else "unknown"
        recs.append(rec)

    # 同式多相统计
    by_formula = defaultdict(list)
    for r in recs:
        by_formula[r["formula"]].append(r)
    dup_groups = {f: rs for f, rs in by_formula.items() if len(rs) > 1}
    n_multi_sg = 0
    spread_all = []
    spread_same = []
    for f, rs in dup_groups.items():
        sgs = {r["sg"] for r in rs if r["sg"] is not None}
        if len(sgs) > 1:
            n_multi_sg += 1
        vals = [r["Tc_field_new"] for r in rs if math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0]
        if len(vals) > 1:
            spread_all.append(max(vals) / min(vals))
        keys = defaultdict(list)
        for r in rs:
            if math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0:
                keys[r["phase_key"]].append(r["Tc_field_new"])
        for k, v in keys.items():
            if len(v) > 1 and min(v) > 0:
                spread_same.append(max(v) / min(v))

    # 逐个公式的相簇
    clusters = {}
    for f, rs in dup_groups.items():
        keys = defaultdict(list)
        for r in rs:
            keys[r["phase_key"]].append(r)
        clusters[f] = [
            {"phase_key": k, "n": len(v), "sg": v[0]["sg"], "sg_symbol": v[0]["sg_symbol"],
             "V_per_atom_mean": round(float(np.mean([x["V_per_atom"] for x in v])), 2),
             "jids": [x["jid"] for x in v],
             "Tc_field_new": [round(x["Tc_field_new"], 2) if math.isfinite(x["Tc_field_new"]) else None for x in v],
             "exp_tc": [round(x["exp_tc"], 2) if math.isfinite(x["exp_tc"]) else None for x in v]}
            for k, v in keys.items()
        ]

    case_names = ["MoN", "ZrN", "TiO", "NbN", "FeN", "MnN", "VC", "MgB2"]
    cases = {f: {
        "n_records": len(by_formula.get(f, [])),
        "space_groups": sorted({r["sg"] for r in by_formula.get(f, []) if r["sg"] is not None}),
        "clusters": clusters.get(f, []),
    } for f in case_names}

    out = {
        "n_records": len(recs),
        "n_formulas": len(by_formula),
        "n_duplicate_formulas": len(dup_groups),
        "n_formulas_with_multiple_spacegroups": n_multi_sg,
        "formula_spread_all_median": round(float(np.median(spread_all)), 3) if spread_all else None,
        "formula_spread_all_q90": round(float(np.percentile(spread_all, 90)), 3) if spread_all else None,
        "phase_spread_same_median": round(float(np.median(spread_same)), 3) if spread_same else None,
        "phase_spread_same_q90": round(float(np.percentile(spread_same, 90)), 3) if spread_same else None,
        "cases": cases,
        "records": recs,
    }
    OUT_JSON.write_text(json.dumps(out, ensure_ascii=False, indent=2))
    cols = ["jid", "formula", "sg", "sg_symbol", "V_per_atom", "nearest_nn", "n_atoms",
            "elements", "phase_key", "Tc_field_new", "Tc_a2f_AD_new", "exp_tc",
            "grade", "flags", "stable"]
    with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in recs:
            w.writerow({k: r.get(k, "") for k in cols})
    # 控制台摘要
    print(json.dumps({k: out[k] for k in ("n_records", "n_formulas", "n_duplicate_formulas",
                                          "n_formulas_with_multiple_spacegroups",
                                          "formula_spread_all_median", "formula_spread_all_q90",
                                          "phase_spread_same_median", "phase_spread_same_q90")},
                     ensure_ascii=False, indent=2))
    for f in case_names:
        c = cases[f]
        print("\n", f, "space_groups", c["space_groups"], "records", c["n_records"])
        for cl in c["clusters"]:
            print("  ", cl["phase_key"], cl["sg_symbol"], "n", cl["n"], "V/atom", cl["V_per_atom_mean"],
                  "jids", cl["jids"], "Tc", cl["Tc_field_new"], "exp", cl["exp_tc"])


if __name__ == "__main__":
    main()
