#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""jarvis1058_phase_funnel.py — 把结构相指纹接进 1058 漏斗。

在同式合并之前先按 (formula, phase_key) 分相；同相内取最好结构，不同相分开排名。
输入：screen_results_fixed.csv、phase_identity_jarvis.csv、实验Tc_匹配.json
输出：ZeroGPU/results/jarvis1058_phase_funnel.json
      ZeroGPU/results/jarvis1058_phase_candidates.csv
"""
from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCREEN = ROOT / "_staging" / "超导筛选_20261214" / "screen_results_fixed.csv"
PHASE = ROOT / "ZeroGPU" / "results" / "phase_identity_jarvis.csv"
PAIRS = ROOT / "_staging" / "实验Tc_匹配.json"
OUT_JSON = ROOT / "ZeroGPU" / "results" / "jarvis1058_phase_funnel.json"
OUT_CSV = ROOT / "ZeroGPU" / "results" / "jarvis1058_phase_candidates.csv"


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def main():
    rows = {r["jid"]: r for r in csv.DictReader(open(SCREEN, encoding="utf-8"))}
    phases = {r["jid"]: r for r in csv.DictReader(open(PHASE, encoding="utf-8"))}
    pairs = {p["jid"]: float(p["Tc_exp"]) for p in json.load(open(PAIRS, encoding="utf-8"))["pairs"]
             if p.get("Tc_exp") is not None}
    recs = []
    for jid, r in rows.items():
        p = phases.get(jid, {})
        for k in ("Tc_field_new", "Tc_field_AD_new", "Tc_a2f_AD_new", "lam_field", "wlog_field", "exp_tc_median"):
            r[k] = fnum(r.get(k))
        tf, ta = r["Tc_field_new"], r["Tc_a2f_AD_new"]
        vals = [v for v in (tf, ta) if math.isfinite(v) and v > 0]
        score = min(vals) if vals else float("nan")
        exp_match = (r.get("exp_n") not in ("0", "", None)) or (jid in pairs)
        consistent = (math.isfinite(tf) and tf > 0 and math.isfinite(ta) and ta > 0
                      and 2 / 3 <= tf / ta <= 1.5)
        rec = dict(r)
        rec.update({
            "stable": p.get("stable", "").strip() == "True" or p.get("stable") == "True",
            "sg": p.get("sg", ""), "sg_symbol": p.get("sg_symbol", ""),
            "V_per_atom": fnum(p.get("V_per_atom")), "phase_key": p.get("phase_key", "unknown"),
            "formula_p": p.get("formula", r.get("formula", "")),
            "score": score, "exp_match": exp_match, "consistent": consistent,
            "exp_tc": pairs.get(jid, r["exp_tc_median"]),
        })
        recs.append(rec)

    # 同式在“别的相”有实测吗
    formula_phases = defaultdict(set)
    formula_measured_phases = defaultdict(set)
    for r in recs:
        formula_phases[r["formula_p"]].add(r["phase_key"])
        if r["exp_match"]:
            formula_measured_phases[r["formula_p"]].add(r["phase_key"])

    S0 = recs
    S1 = [r for r in S0 if math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0]
    S2 = [r for r in S1 if r["stable"]]
    S3 = [r for r in S2 if r["grade"] == "A"]
    S4 = [r for r in S3 if not r["exp_match"]]
    S5 = [r for r in S4 if r["consistent"]]

    # 相级合并
    by_phase = defaultdict(list)
    for r in S5:
        by_phase[(r["formula_p"], r["phase_key"])].append(r)
    phase_cands = []
    for key, rs in by_phase.items():
        best = max(rs, key=lambda r: r["score"])
        best = dict(best)
        best["n_in_phase"] = len(rs)
        best["same_formula_other_phase_exp"] = any(
            ph != best["phase_key"] for ph in formula_measured_phases.get(best["formula_p"], set())
        )
        phase_cands.append(best)
    phase_cands.sort(key=lambda r: -r["score"])

    # 旧的公式级合并（同口径 S5）用于比较
    by_formula = defaultdict(list)
    for r in S5:
        by_formula[r["formula_p"]].append(r)
    formula_cands = []
    for f, rs in by_formula.items():
        best = max(rs, key=lambda r: r["score"])
        formula_cands.append(best)
    formula_cands.sort(key=lambda r: -r["score"])

    # 同式多相但只有单相入 S5 的警告数
    multi_phase_dropped = sum(1 for f, ps in formula_phases.items() if len(ps) > 1)

    out = {
        "funnel": {"S0": len(S0), "S1": len(S1), "S2": len(S2), "S3": len(S3),
                   "S4": len(S4), "S5": len(S5),
                   "formula_candidates": len(formula_cands),
                   "phase_candidates": len(phase_cands),
                   "formulas_with_multiple_phases": multi_phase_dropped},
        "T1_phase_top": [
            {"rank": i + 1, "formula": r["formula_p"], "jid": r["jid"], "sg": r["sg"],
             "sg_symbol": r["sg_symbol"], "phase_key": r["phase_key"],
             "V_per_atom": round(r["V_per_atom"], 2) if math.isfinite(r["V_per_atom"]) else None,
             "score": round(r["score"], 3), "Tc_field_new": round(r["Tc_field_new"], 3),
             "Tc_a2f_AD_new": round(r["Tc_a2f_AD_new"], 3) if math.isfinite(r["Tc_a2f_AD_new"]) else None,
             "lam_field": round(r["lam_field"], 3), "wlog_field": round(r["wlog_field"], 1),
             "same_formula_other_phase_exp": bool(r["same_formula_other_phase_exp"]),
             "n_in_phase": r["n_in_phase"]}
            for i, r in enumerate(phase_cands[:60])
        ],
        "same_formula_other_phase_exp_top": [
            {"formula": r["formula_p"], "jid": r["jid"], "sg_symbol": r["sg_symbol"],
             "score": round(r["score"], 3)}
            for r in phase_cands if r["same_formula_other_phase_exp"]
        ][:60],
    }
    OUT_JSON.write_text(json.dumps(out, ensure_ascii=False, indent=2))
    cols = ["formula", "jid", "sg", "sg_symbol", "phase_key", "V_per_atom", "score",
            "Tc_field_new", "Tc_a2f_AD_new", "lam_field", "wlog_field", "same_formula_other_phase_exp", "n_in_phase"]
    with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for i, r in enumerate(phase_cands[:60]):
            w.writerow({"formula": r["formula_p"], "jid": r["jid"], "sg": r["sg"],
                        "sg_symbol": r["sg_symbol"], "phase_key": r["phase_key"],
                        "V_per_atom": round(r["V_per_atom"], 2) if math.isfinite(r["V_per_atom"]) else "",
                        "score": round(r["score"], 3), "Tc_field_new": round(r["Tc_field_new"], 3),
                        "Tc_a2f_AD_new": round(r["Tc_a2f_AD_new"], 3) if math.isfinite(r["Tc_a2f_AD_new"]) else "",
                        "lam_field": round(r["lam_field"], 3), "wlog_field": round(r["wlog_field"], 1),
                        "same_formula_other_phase_exp": r["same_formula_other_phase_exp"], "n_in_phase": r["n_in_phase"]})
    print(json.dumps(out["funnel"], ensure_ascii=False, indent=2))
    for r in out["T1_phase_top"][:30]:
        print(f"{r['rank']:2d} {r['formula']:10s} {r['jid']:14s} {r['sg_symbol']:10s} score={r['score']:6.2f} "
              f"Tc={r['Tc_field_new']:6.2f} lam={r['lam_field']:.2f} w={r['wlog_field']:5.0f} "
              f"otherExp={r['same_formula_other_phase_exp']}")


if __name__ == "__main__":
    main()
