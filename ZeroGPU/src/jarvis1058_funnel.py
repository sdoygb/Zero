#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""jarvis1058_funnel.py — JARVIS-SuperconDB 1058 条的分层筛查漏斗。

输入：
  _staging/超导筛选_20261214/screen_results_fixed.csv  （2026-12-14 修正 μ* 链重算表）
  _staging/材料库/jarvis_epc_data_figshare_1058.json    （原始 JARVIS 条目，取 stability）
输出：
  ZeroGPU/results/jarvis1058_funnel.json
  ZeroGPU/results/jarvis1058_funnel_ranked.csv
  ZeroGPU/results/jarvis1058_funnel_candidates.csv

漏斗（逐级）：
  S0 全表 1058
  S1 Tc_field_new 有限且为正
  S2 JARVIS stability == stable
  S3 输入质量 A（无 flags）
  S4 未匹配外部实测集（exp_n == 0）
  S5 两法一致：Tc_field_new / Tc_a2f_AD_new ∈ [2/3, 3/2]
  S6 公式级合并（同式取保守分最高结构；保守分 = min(Tc_field_new, Tc_a2f_AD_new)）
另列：
  T1 清洁未匹配候选（S6）
  T1c 清洁已匹配校准（A/stability/exp_match）
  T2 有输入告警的稳定未匹配候选（B级，待输入修复）
  T3 强耦合（λ>1.5，AD 外推区）
  T4 多形体风险（同式 Tc 跨度 >2×）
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
OUTDIR = ROOT / "ZeroGPU" / "results"


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def score(r):
    tf = r["Tc_field_new"]
    ta = r["Tc_a2f_AD_new"]
    vals = [tf] if math.isfinite(tf) and tf > 0 else []
    if math.isfinite(ta) and ta > 0:
        vals.append(ta)
    return min(vals) if vals else float("nan")


def load():
    rows = list(csv.DictReader(open(SCREEN, encoding="utf-8")))
    raw = {x["jid"]: x for x in json.load(open(RAW, encoding="utf-8"))}
    pair_rows = json.load(open(PAIRS, encoding="utf-8"))["pairs"]
    pair_tc = {p["jid"]: float(p["Tc_exp"]) for p in pair_rows if p.get("Tc_exp") is not None}
    for r in rows:
        r["stable"] = raw.get(r["jid"], {}).get("stability") == "stable"
        for k in ("Tc_field_new", "Tc_field_AD_new", "Tc_a2f_AD_new",
                  "lam_field", "wlog_field", "exp_tc_median"):
            r[k] = fnum(r.get(k))
        r["exp_match_csv"] = (r.get("exp_n") not in ("0", "", None))
        r["exp_match_pair"] = r["jid"] in pair_tc
        r["exp_tc_pair"] = pair_tc.get(r["jid"], float("nan"))
        r["exp_match"] = r["exp_match_csv"] or r["exp_match_pair"]
        if not (math.isfinite(r["exp_tc_median"]) and r["exp_tc_median"] > 0) and math.isfinite(r["exp_tc_pair"]):
            r["exp_tc_median"] = r["exp_tc_pair"]
        elif math.isfinite(r["exp_tc_pair"]) and r["exp_tc_pair"] > 0:
            r["exp_tc_median"] = float(statistics.median([r["exp_tc_median"], r["exp_tc_pair"]]))
        r["strong_coupling"] = r["lam_field"] > 1.5
        r["score"] = score(r)
        r["consistent"] = (
            math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0
            and math.isfinite(r["Tc_a2f_AD_new"]) and r["Tc_a2f_AD_new"] > 0
            and (2.0 / 3.0) <= r["Tc_field_new"] / r["Tc_a2f_AD_new"] <= 1.5
        )
        tf, tad = r["Tc_field_AD_new"], r["Tc_a2f_AD_new"]
        r["Tc_band_low"] = r["score"]
        highs = [x for x in (tf, tad) if math.isfinite(x) and x > 0]
        r["Tc_band_high"] = max(highs) if highs else float("nan")
    return rows


def formula_stats(rows):
    by = defaultdict(list)
    for r in rows:
        if math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0:
            by[r["formula"]].append(r)
    stats = {}
    for f, rs in by.items():
        vals = [r["Tc_field_new"] for r in rs]
        lo, hi = min(vals), max(vals)
        stats[f] = {
            "n_struct": len(rs),
            "min": lo,
            "max": hi,
            "spread": (hi / lo) if lo > 0 else float("inf"),
        }
    return stats, by


def best_formula(rows, pool):
    by = defaultdict(list)
    for r in pool:
        if math.isfinite(r["score"]) and r["score"] > 0:
            by[r["formula"]].append(r)
    out = []
    for f, rs in by.items():
        best = max(rs, key=lambda r: r["score"])
        best = dict(best)
        best["n_struct_pool"] = len(rs)
        best["n_struct_all"] = sum(1 for x in rows if x["formula"] == f)
        out.append(best)
    out.sort(key=lambda r: -r["score"])
    return out


def main():
    rows = load()
    stats, by = formula_stats(rows)
    s0 = rows
    s1 = [r for r in s0 if math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0]
    s2 = [r for r in s1 if r["stable"]]
    s3 = [r for r in s2 if r["grade"] == "A"]
    s4 = [r for r in s3 if not r["exp_match"]]
    s5 = [r for r in s4 if r["consistent"]]
    t1_records = best_formula(rows, s5)
    t1c_records = best_formula(rows, [r for r in s3 if r["exp_match"]])
    t2_records = best_formula(rows, [r for r in s2 if r["grade"] == "B" and not r["exp_match"]])
    t3_records = best_formula(rows, [r for r in s0 if r["strong_coupling"] and math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0])
    t4 = sorted(
        [(f, st) for f, st in stats.items() if st["n_struct"] > 1 and st["spread"] > 2.0],
        key=lambda x: -x[1]["spread"],
    )

    # 验证：A 级稳定且有外部匹配的式，实测 >=10K 的阳性
    pos_f = sorted({
        r["formula"] for r in s3 if r["exp_match"]
        and math.isfinite(r["exp_tc_median"]) and r["exp_tc_median"] >= 10.0
    })
    # 全表所有式按 score 排序（A 稳定、有限），看这些阳性的名次
    elig = best_formula(rows, [r for r in rows if r["grade"] == "A" and r["stable"] and math.isfinite(r["score"])])
    rank = {r["formula"]: i + 1 for i, r in enumerate(elig)}
    hit_by_k = {}
    for k in (5, 10, 20, 50, 100):
        hits = [f for f in pos_f if rank.get(f, 10**9) <= k]
        hit_by_k[str(k)] = {
            "hits": len(hits),
            "precision": round(len(hits) / k, 4),
            "recall": round(len(hits) / len(pos_f), 4) if pos_f else 0.0,
            "formulas": hits,
        }

    # 漏斗口径检查
    fun = {
        "S0_all": len(s0),
        "S1_finite_Tc": len(s1),
        "S2_stable": len(s2),
        "S3_gradeA": len(s3),
        "S4_unmeasured_A_stable": len(s4),
        "S4_unique_formulas": len({r["formula"] for r in s4}),
        "S5_consistent": len(s5),
        "S5_unique_formulas": len({r["formula"] for r in s5}),
        "T1_candidates": len(t1_records),
        "T1c_calibration": len(t1c_records),
        "T2_flagged": len(t2_records),
        "T3_strong": len(t3_records),
        "T4_polymorph": len(t4),
        "grade_counts": dict(Counter(r["grade"] for r in s0)),
        "flag_counts": dict(Counter(f for r in s0 for f in (r["flags"].split(",") if r["flags"] else []) if f)),
        "stability_counts": dict(Counter("stable" if r["stable"] else "unstable" for r in s0)),
        "external_matches_formulas": len({r["formula"] for r in s0 if r["exp_match"]}),
        "external_match_csv_records": sum(1 for r in s0 if r["exp_match_csv"]),
        "external_match_pair_records": sum(1 for r in s0 if r["exp_match_pair"]),
        "external_positives_A_stable_ge10": pos_f,
    }

    def slim(r):
        return {
            "jid": r["jid"], "formula": r["formula"], "score": round(r["score"], 4) if math.isfinite(r["score"]) else None,
            "Tc_field_new": round(r["Tc_field_new"], 3) if math.isfinite(r["Tc_field_new"]) else None,
            "Tc_field_AD_new": round(r["Tc_field_AD_new"], 3) if math.isfinite(r["Tc_field_AD_new"]) else None,
            "Tc_a2f_AD_new": round(r["Tc_a2f_AD_new"], 3) if math.isfinite(r["Tc_a2f_AD_new"]) else None,
            "Tc_band_low": round(r["Tc_band_low"], 3) if math.isfinite(r["Tc_band_low"]) else None,
            "Tc_band_high": round(r["Tc_band_high"], 3) if math.isfinite(r["Tc_band_high"]) else None,
            "lam_field": round(r["lam_field"], 4) if math.isfinite(r["lam_field"]) else None,
            "wlog_field": round(r["wlog_field"], 2) if math.isfinite(r["wlog_field"]) else None,
            "grade": r["grade"], "stable": r["stable"], "flags": r["flags"],
            "exp_match": r["exp_match"],
            "exp_tc_median": (round(r["exp_tc_median"], 2) if math.isfinite(r["exp_tc_median"]) else None),
            "n_struct_all": r.get("n_struct_all"),
            "n_struct_pool": r.get("n_struct_pool"),
            "polymorph_spread": (round(stats[r["formula"]]["spread"], 3) if r["formula"] in stats else None),
            "strong_coupling": r["strong_coupling"],
        }

    out = {
        "meta": {
            "source_screen": str(SCREEN),
            "source_raw": str(RAW),
            "source_pairs": str(PAIRS),
            "funnel": fun,
            "note": "候选排序用保守分 min(Tc_field_new, Tc_a2f_AD_new)；T1 为 A级/稳定/未匹配外部集/两法一致；外部匹配集只有 79 式，未匹配不等于文献未测。",
        },
        "validation_A_stable_measured": {
            "positives_ge10": pos_f,
            "n_positives": len(pos_f),
            "hit_by_k": hit_by_k,
            "formula_ranks": {f: rank.get(f) for f in pos_f},
        },
        "T1_top": [slim(r) for r in t1_records[:60]],
        "T1c_top": [slim(r) for r in t1c_records[:30]],
        "T2_top": [slim(r) for r in t2_records[:30]],
        "T3_top": [slim(r) for r in t3_records[:30]],
        "T4_top": [
            {"formula": f, "n_struct": st["n_struct"], "min_Tc": round(st["min"], 3),
             "max_Tc": round(st["max"], 3), "spread": round(st["spread"], 3)}
            for f, st in t4[:30]
        ],
    }
    OUTDIR.mkdir(parents=True, exist_ok=True)
    (OUTDIR / "jarvis1058_funnel.json").write_text(json.dumps(out, indent=2, ensure_ascii=False))

    # 全记录表（附 tier 标签）
    def tier_of(r):
        if r["jid"] in {x["jid"] for x in t1_records[:60]}:
            return "T1_clean_unmeasured"
        if r["jid"] in {x["jid"] for x in t1c_records[:30]}:
            return "T1c_calibration"
        if r["jid"] in {x["jid"] for x in t2_records[:30]}:
            return "T2_flagged"
        if r["jid"] in {x["jid"] for x in t3_records[:30]}:
            return "T3_strong"
        return ""
    tmap = {x["jid"]: tier_of(x) for x in rows}
    cols = list(rows[0].keys())
    with open(OUTDIR / "jarvis1058_funnel_ranked.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["tier"] + cols)
        w.writeheader()
        for r in sorted(rows, key=lambda x: (-(x["score"] if math.isfinite(x["score"]) else -1), x["formula"])):
            row = {k: r.get(k, "") for k in cols}
            row["tier"] = tmap[r["jid"]]
            for k in ("Tc_field_new", "Tc_field_AD_new", "Tc_a2f_AD_new", "lam_field", "wlog_field", "score"):
                if isinstance(row.get(k), float) and not math.isfinite(row[k]):
                    row[k] = ""
            w.writerow(row)
    with open(OUTDIR / "jarvis1058_funnel_candidates.csv", "w", newline="", encoding="utf-8") as fh:
        cols2 = ["tier", "jid", "formula", "score", "Tc_field_new", "Tc_field_AD_new", "Tc_a2f_AD_new",
                 "lam_field", "wlog_field", "grade", "stable", "flags", "exp_match", "exp_tc_median",
                 "polymorph_spread", "strong_coupling"]
        w = csv.DictWriter(fh, fieldnames=cols2)
        w.writeheader()
        for tag, recs in (("T1_clean_unmeasured", t1_records[:60]), ("T1c_calibration", t1c_records[:30]),
                          ("T2_flagged", t2_records[:30]), ("T3_strong", t3_records[:30])):
            for r in recs:
                d = slim(r)
                d["tier"] = tag
                w.writerow({k: d.get(k, "") for k in cols2})

    # 控制台摘要
    print(json.dumps({
        "funnel": fun,
        "validation": out["validation_A_stable_measured"],
        "T1_top10": [(x["formula"], x["jid"], x["score"], x["Tc_field_new"], x["Tc_a2f_AD_new"])
                     for x in out["T1_top"][:10]],
        "T2_top10": [(x["formula"], x["jid"], x["score"], x["flags"]) for x in out["T2_top"][:10]],
        "T3_top10": [(x["formula"], x["jid"], x["score"], x["lam_field"], x["wlog_field"], x["grade"], x["stable"]) for x in out["T3_top"][:10]],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
