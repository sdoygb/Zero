#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""known_sc_fullspec.py — 已知超导：全谱 Eliashberg vs 两矩 AD vs 实验。

输入：
  /Users/oygb/Downloads/Zero261117/data/eliashberg_full.json（672 条 α²F 全谱解，μ*=0.10）
  _staging/实验Tc_匹配.json（74 对 jid 实测）
  _staging/超导筛选_20261214/screen_results_fixed.csv（组成匹配实测中位）
输出：
  ZeroGPU/results/known_sc_fullspec.json
"""
from __future__ import annotations

import csv
import json
import math
import statistics
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
FULL = Path("/Users/oygb/Downloads/Zero261117/data/eliashberg_full.json")
PAIRS = ROOT / "_staging" / "实验Tc_匹配.json"
SCREEN = ROOT / "_staging" / "超导筛选_20261214" / "screen_results_fixed.csv"
OUT = ROOT / "ZeroGPU" / "results" / "known_sc_fullspec.json"

CLASSIC = [
    ("Al", "JVASP-816"), ("Pb", "JVASP-961"), ("Nb", "JVASP-934"),
    ("V", "JVASP-14837"), ("Ta", "JVASP-1014"), ("MgB2", "JVASP-19821"),
    ("Nb3Sn", "JVASP-19668"), ("Nb3Si", "JVASP-15938"), ("CNb", "JVASP-19889"),
    ("NNb", "JVASP-36335"), ("SiV3", "JVASP-14960"), ("NbRu3", "JVASP-16588"),
    ("NZr", "JVASP-19679"), ("OTi", "JVASP-50092"), ("MoNiP", "JVASP-14900"),
]


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def metrics(pred, exp):
    p = np.asarray(pred, float)
    e = np.asarray(exp, float)
    m = np.isfinite(p) & np.isfinite(e) & (p > 0) & (e > 0)
    p, e = p[m], e[m]
    if len(p) < 3:
        return {"n": int(len(p))}
    r = p / e
    return {
        "n": int(len(p)),
        "median_ratio": round(float(np.median(r)), 4),
        "q25": round(float(np.percentile(r, 25)), 4),
        "q75": round(float(np.percentile(r, 75)), 4),
        "within_0.5_2": round(float(np.mean((r >= 0.5) & (r <= 2))), 4),
        "within_1_3_3": round(float(np.mean((r >= 1 / 3) & (r <= 3))), 4),
        "spearman": round(float(spearmanr(p, e).statistic), 4),
        "mae_K": round(float(np.mean(np.abs(p - e))), 4),
    }


def main():
    d = json.load(open(FULL, encoding="utf-8"))
    rows = {r["jid"]: r for r in d["rows"]}
    pairs = {p["jid"]: float(p["Tc_exp"]) for p in json.load(open(PAIRS, encoding="utf-8"))["pairs"]
             if p.get("Tc_exp") is not None}
    screen = {r["jid"]: r for r in csv.DictReader(open(SCREEN, encoding="utf-8"))}
    recs = []
    for jid, r in rows.items():
        s = screen.get(jid, {})
        exp = pairs.get(jid, fnum(s.get("exp_tc_median")))
        if not (math.isfinite(exp) and exp > 0):
            continue
        recs.append({
            "jid": jid, "formula": s.get("formula", ""),
            "lam": r["lam"], "wlog_K": r["wlog_K"],
            "Tc_full": r["Tc_full"], "Tc_AD": r["Tc_AD"],
            "ratio_full_AD": r["ratio"], "debye_base": r.get("debye_base"),
            "shape_effect": r.get("shape_effect"),
            "stability": r.get("stability", ""), "Tc_exp": exp,
            "r_full": r["Tc_full"] / exp, "r_AD": r["Tc_AD"] / exp,
        })
    out = {
        "n_full_rows": d.get("n_used"),
        "mu_star": d.get("mu_star"),
        "n_matched_experiment": len(recs),
        "metrics_full_vs_exp": metrics([r["Tc_full"] for r in recs], [r["Tc_exp"] for r in recs]),
        "metrics_AD_vs_exp": metrics([r["Tc_AD"] for r in recs], [r["Tc_exp"] for r in recs]),
        "metrics_full_vs_AD": metrics([r["Tc_full"] for r in recs], [r["Tc_AD"] for r in recs]),
        "strong_coupling_subset": {
            "n": sum(1 for r in recs if r["lam"] > 1.5),
            "metrics_full": metrics([r["Tc_full"] for r in recs if r["lam"] > 1.5],
                                    [r["Tc_exp"] for r in recs if r["lam"] > 1.5]),
            "metrics_AD": metrics([r["Tc_AD"] for r in recs if r["lam"] > 1.5],
                                  [r["Tc_exp"] for r in recs if r["lam"] > 1.5]),
        },
        "classic": [],
        "largest_improvements": [],
    }
    by_jid = {r["jid"]: r for r in recs}
    for name, jid in CLASSIC:
        r = by_jid.get(jid)
        if r:
            c = dict(r); c["name"] = name
            out["classic"].append(c)
    # 全谱相对 AD 改善最大（按 |ln(r_full/r_AD)|）
    for r in sorted(recs, key=lambda x: abs(math.log(max(x["r_full"], 1e-12) / max(x["r_AD"], 1e-12))), reverse=True)[:20]:
        out["largest_improvements"].append({
            "jid": r["jid"], "formula": r["formula"], "lam": r["lam"],
            "Tc_full": r["Tc_full"], "Tc_AD": r["Tc_AD"], "Tc_exp": r["Tc_exp"],
            "r_full": round(r["r_full"], 3), "r_AD": round(r["r_AD"], 3),
        })
    OUT.write_text(json.dumps(out, ensure_ascii=False, indent=2))
    print(json.dumps({k: out[k] for k in ("n_matched_experiment", "metrics_full_vs_exp", "metrics_AD_vs_exp",
                                          "strong_coupling_subset")}, ensure_ascii=False, indent=2))
    print("\nCLASSIC")
    for c in out["classic"]:
        print(f"{c['name']:7s} lam={c['lam']:5.2f} Tc_full={c['Tc_full']:7.2f} Tc_AD={c['Tc_AD']:7.2f} "
              f"exp={c['Tc_exp']:6.2f} r_full={c['r_full']:5.2f} r_AD={c['r_AD']:5.2f} stab={c['stability']}")


if __name__ == "__main__":
    main()
