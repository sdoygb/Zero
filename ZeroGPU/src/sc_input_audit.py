#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sc_input_audit.py — 已知超导验证的输入体检 + 结构→λ 理论基准集。

输入：
  _staging/超导筛选_20261214/screen_results_fixed.csv
  _staging/材料库/jarvis_epc_data_figshare_1058.json
  _staging/实验Tc_匹配.json
输出：
  ZeroGPU/results/sc_input_audit.json
  ZeroGPU/results/sc_theory_benchmark.csv
"""
from __future__ import annotations

import csv
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCREEN = ROOT / "_staging" / "超导筛选_20261214" / "screen_results_fixed.csv"
RAW = ROOT / "_staging" / "材料库" / "jarvis_epc_data_figshare_1058.json"
PAIRS = ROOT / "_staging" / "实验Tc_匹配.json"
OUT_JSON = ROOT / "ZeroGPU" / "results" / "sc_input_audit.json"
OUT_CSV = ROOT / "ZeroGPU" / "results" / "sc_theory_benchmark.csv"

CLASSIC = [
    ("Al", "JVASP-816"), ("Pb", "JVASP-961"), ("Nb", "JVASP-934"),
    ("V", "JVASP-14837"), ("Ta", "JVASP-1014"), ("Sn", "JVASP-14601"),
    ("B2Mg", "JVASP-19821"), ("Nb3Sn", "JVASP-19668"), ("Nb3Si", "JVASP-15938"),
    ("CNb", "JVASP-19889"), ("NNb", "JVASP-36335"), ("SiV3", "JVASP-14960"),
    ("NbRu3", "JVASP-16588"), ("MoN", "JVASP-116343"), ("NZr", "JVASP-19679"),
    ("OTi", "JVASP-50092"), ("MoNiP", "JVASP-14900"), ("CMo", "JVASP-14490"),
]


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def rel(a, b):
    if not (math.isfinite(a) and math.isfinite(b) and a > 0 and b > 0):
        return float("nan")
    return abs(math.log(a / b))


def main():
    rows = list(csv.DictReader(open(SCREEN, encoding="utf-8")))
    raw = {x["jid"]: x for x in json.load(open(RAW, encoding="utf-8"))}
    pairs = {p["jid"]: float(p["Tc_exp"]) for p in json.load(open(PAIRS, encoding="utf-8"))["pairs"]
             if p.get("Tc_exp") is not None}
    for r in rows:
        r["stable"] = raw.get(r["jid"], {}).get("stability") == "stable"
        for k in ("Tc_field_new", "Tc_field_AD_new", "Tc_a2f_AD_new", "lam_field", "wlog_field",
                  "lam_a2f", "wlog_a2f", "exp_tc_median"):
            r[k] = fnum(r.get(k))
        r["exp_pair"] = pairs.get(r["jid"], float("nan"))
        r["exp"] = r["exp_pair"] if math.isfinite(r["exp_pair"]) else r["exp_tc_median"]
        r["exp_match"] = (r.get("exp_n") not in ("0", "", None)) or (r["jid"] in pairs)
        r["dlam"] = rel(r["lam_field"], r["lam_a2f"])
        r["dwlog"] = rel(r["wlog_field"], r["wlog_a2f"])
        r["ratio"] = (r["Tc_field_new"] / r["exp"]) if (math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0
                                                         and math.isfinite(r["exp"]) and r["exp"] > 0) else float("nan")
        r["internal_consistent"] = (
            math.isfinite(r["dlam"]) and r["dlam"] <= math.log(1.25)
            and math.isfinite(r["dwlog"]) and r["dwlog"] <= math.log(1.25)
        )

    # 同式多结构跨度
    by_formula = defaultdict(list)
    for r in rows:
        if math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0:
            by_formula[r["formula"]].append(r["Tc_field_new"])
    spread = {}
    for f, vals in by_formula.items():
        if len(vals) > 1 and min(vals) > 0:
            spread[f] = max(vals) / min(vals)

    matched = [r for r in rows if r["exp_match"] and math.isfinite(r["exp"]) and r["exp"] > 0
               and math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0]
    # 质量/内部一致性与误差
    def count(pred):
        return sum(1 for r in matched if pred(r))

    audit = {
        "n_records": len(rows),
        "n_matched_records": len(matched),
        "matched_formulas": len({r["formula"] for r in matched}),
        "n_stable": sum(1 for r in rows if r["stable"]),
        "n_gradeA_stable": sum(1 for r in rows if r["grade"] == "A" and r["stable"]),
        "matched_quality": {
            "gradeA": count(lambda r: r["grade"] == "A"),
            "gradeA_stable": count(lambda r: r["grade"] == "A" and r["stable"]),
            "internal_consistent": count(lambda r: bool(r["internal_consistent"])),
            "gradeA_stable_internal_consistent": count(lambda r: r["grade"] == "A" and r["stable"] and bool(r["internal_consistent"])),
            "within_2x": count(lambda r: 0.5 <= r["ratio"] <= 2.0),
            "A_stable_consistent_within_2x": count(lambda r: r["grade"] == "A" and r["stable"] and bool(r["internal_consistent"]) and 0.5 <= r["ratio"] <= 2.0),
            "A_stable_consistent_outside_2x": count(lambda r: r["grade"] == "A" and r["stable"] and bool(r["internal_consistent"]) and not (0.5 <= r["ratio"] <= 2.0)),
            "A_stable_consistent_outside_2x_formulas": sorted({r["formula"] for r in matched
                                                                 if r["grade"] == "A" and r["stable"] and bool(r["internal_consistent"]) and not (0.5 <= r["ratio"] <= 2.0)}),
            "strong_coupling_matched": count(lambda r: r["lam_field"] > 1.5),
            "polymorph_risk_matched": count(lambda r: spread.get(r["formula"], 1.0) > 2.0),
        },
        "dlam_quantiles_A_stable": [round(float(x), 4) for x in
                                    sorted(r["dlam"] for r in rows
                                           if r["grade"] == "A" and r["stable"] and math.isfinite(r["dlam"]))[::max(1, sum(1 for r in rows if r["grade"] == "A" and r["stable"] and math.isfinite(r["dlam"])) // 10)]][:12],
    }

    # 基准集
    bench = []
    by_jid = {r["jid"]: r for r in rows}
    for name, jid in CLASSIC:
        r = by_jid.get(jid)
        if not r:
            continue
        x = raw.get(jid, {})
        els = x.get("atoms", {}).get("elements", [])
        exp = r["exp"]
        if not (math.isfinite(exp) and exp > 0):
            continue
        ratio = r["ratio"]
        if not math.isfinite(ratio):
            category = "nonphysical_or_zero"
        elif r["lam_field"] > 1.5:
            category = "strong_coupling"
        elif spread.get(r["formula"], 1.0) > 2.0 and r["formula"] in ("MoN", "NZr", "OTi"):
            category = "structure_identity_or_input"
        elif 0.5 <= ratio <= 2.0:
            category = "good_2x"
        elif bool(r["internal_consistent"]) and r["grade"] == "A":
            category = "internally_consistent_but_off"
        else:
            category = "input_flagged_or_other"
        bench.append({
            "name": name, "jid": jid, "formula": r["formula"],
            "n_atoms": len(els), "elements": "+".join(sorted(set(els))),
            "lam_field": r["lam_field"], "lam_a2f": r["lam_a2f"], "dlam": r["dlam"],
            "wlog_field": r["wlog_field"], "wlog_a2f": r["wlog_a2f"], "dwlog": r["dwlog"],
            "Tc_field_new": r["Tc_field_new"], "Tc_a2f_AD_new": r["Tc_a2f_AD_new"],
            "Tc_exp": exp, "ratio": ratio,
            "grade": r["grade"], "flags": r["flags"], "stable": r["stable"],
            "polymorph_spread": spread.get(r["formula"]),
            "category": category,
        })
    bench.sort(key=lambda x: (x["category"] != "good_2x", x["ratio"] if math.isfinite(x["ratio"]) else 0))
    audit["benchmark_counts"] = dict(Counter(x["category"] for x in bench))

    OUT_JSON.write_text(json.dumps({"audit": audit, "benchmark": bench}, ensure_ascii=False, indent=2))
    cols = list(bench[0].keys()) if bench else []
    with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(bench)
    print(json.dumps(audit, ensure_ascii=False, indent=2))
    print("\nBENCHMARK")
    for b in bench:
        print(f"{b['category']:32s} {b['name']:7s} {b['jid']:13s} lam={b['lam_field']:.2f} "
              f"dlam={b['dlam'] if math.isfinite(b['dlam']) else -1:.3f} "
              f"Tc={b['Tc_field_new']:.2f} exp={b['Tc_exp']:.2f} r={b['ratio']:.3f} flags={b['flags']}")


if __name__ == "__main__":
    main()
