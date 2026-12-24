#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""known_sc_validation.py — 已知超导的计算 vs 实验对表。

输入：
  _staging/超导筛选_20261214/screen_results_fixed.csv（修正 μ* 链重算 1058 条）
  _staging/实验Tc_匹配.json（74 对 jid 对齐实测）
输出：
  ZeroGPU/results/known_sc_validation.json
"""
from __future__ import annotations

import csv
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
SCREEN = ROOT / "_staging" / "超导筛选_20261214" / "screen_results_fixed.csv"
PAIRS = ROOT / "_staging" / "实验Tc_匹配.json"
OUT = ROOT / "ZeroGPU" / "results" / "known_sc_validation.json"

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


def metrics(pred, exp):
    p = np.asarray(pred, float)
    e = np.asarray(exp, float)
    m = np.isfinite(p) & np.isfinite(e) & (p > 0) & (e > 0)
    p, e = p[m], e[m]
    if len(p) < 3:
        return {"n": int(len(p))}
    r = p / e
    sp = spearmanr(p, e)
    return {
        "n": int(len(p)),
        "median_ratio": round(float(np.median(r)), 4),
        "q25": round(float(np.percentile(r, 25)), 4),
        "q75": round(float(np.percentile(r, 75)), 4),
        "within_0.5_2": round(float(np.mean((r >= 0.5) & (r <= 2.0))), 4),
        "within_1_3_3": round(float(np.mean((r >= 1 / 3) & (r <= 3.0))), 4),
        "spearman": round(float(sp.statistic), 4),
        "mae_K": round(float(np.mean(np.abs(p - e))), 4),
        "log_corr": round(float(np.corrcoef(np.log(p), np.log(e))[0, 1]), 4),
    }


def main():
    rows = list(csv.DictReader(open(SCREEN, encoding="utf-8")))
    pairs = json.load(open(PAIRS, encoding="utf-8"))["pairs"]
    pair_tc = {p["jid"]: float(p["Tc_exp"]) for p in pairs if p.get("Tc_exp") is not None}
    by_jid = {r["jid"]: r for r in rows}
    for r in rows:
        for k in ("Tc_field_new", "Tc_field_AD_new", "Tc_a2f_AD_new", "Tc_db", "lam_field", "wlog_field", "exp_tc_median"):
            r[k] = fnum(r.get(k))
        r["exp_pair"] = pair_tc.get(r["jid"], float("nan"))
        r["exp_used"] = r["exp_pair"] if math.isfinite(r["exp_pair"]) else r["exp_tc_median"]

    # 1) 公式级：组成匹配 79 式（用 exp_tc_median，与 validation_fixed 同口径）
    by_formula = defaultdict(list)
    for r in rows:
        if math.isfinite(r["exp_tc_median"]) and r["exp_tc_median"] > 0:
            by_formula[r["formula"]].append(r)

    formula_metrics = {}
    for k in ("Tc_field_new", "Tc_field_AD_new", "Tc_a2f_AD_new", "Tc_db"):
        preds, exps = [], []
        for f, rs in by_formula.items():
            vals = [r[k] for r in rs if math.isfinite(r[k]) and r[k] > 0]
            if vals:
                preds.append(statistics.median(vals))
                exps.append(statistics.median([r["exp_tc_median"] for r in rs if math.isfinite(r["exp_tc_median"])]))
        formula_metrics[k] = metrics(preds, exps)

    # 2) 记录级 104 条（组成匹配）
    rs_csv = [r for r in rows if math.isfinite(r["exp_tc_median"]) and r["exp_tc_median"] > 0]
    record_csv = {k: metrics([r[k] for r in rs_csv], [r["exp_tc_median"] for r in rs_csv])
                  for k in ("Tc_field_new", "Tc_field_AD_new", "Tc_a2f_AD_new", "Tc_db")}

    # 3) jid 对齐 74 对
    rs_pair = [r for r in rows if r["jid"] in pair_tc]
    pair_metrics = {k: metrics([r[k] for r in rs_pair], [pair_tc[r["jid"]] for r in rs_pair])
                    for k in ("Tc_field_new", "Tc_field_AD_new", "Tc_a2f_AD_new", "Tc_db")}

    # 4) 清洁 A 级（公式级、无 flags）
    clean_preds, clean_exps = [], []
    for f, rs in by_formula.items():
        cs = [r for r in rs if r["grade"] == "A" and not r["flags"]]
        vals = [r["Tc_field_new"] for r in cs if math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0]
        if cs and vals:
            clean_preds.append(statistics.median(vals))
            clean_exps.append(statistics.median([r["exp_tc_median"] for r in cs if math.isfinite(r["exp_tc_median"])]))
    clean_metrics = metrics(clean_preds, clean_exps)

    # 5) 经典材料表
    classic = []
    for name, jid in CLASSIC:
        r = by_jid.get(jid)
        if not r:
            continue
        exp = r["exp_used"]
        classic.append({
            "name": name, "jid": jid, "lam": round(r["lam_field"], 4),
            "wlog": round(r["wlog_field"], 1),
            "Tc_field_new": round(r["Tc_field_new"], 3) if math.isfinite(r["Tc_field_new"]) else None,
            "Tc_field_AD_new": round(r["Tc_field_AD_new"], 3) if math.isfinite(r["Tc_field_AD_new"]) else None,
            "Tc_a2f_AD_new": round(r["Tc_a2f_AD_new"], 3) if math.isfinite(r["Tc_a2f_AD_new"]) else None,
            "Tc_db": round(r["Tc_db"], 3) if math.isfinite(r["Tc_db"]) else None,
            "Tc_exp": round(exp, 3) if math.isfinite(exp) else None,
            "ratio_field_exp": round(r["Tc_field_new"] / exp, 3) if (math.isfinite(r["Tc_field_new"]) and math.isfinite(exp) and exp > 0) else None,
            "ratio_a2f_exp": round(r["Tc_a2f_AD_new"] / exp, 3) if (math.isfinite(r["Tc_a2f_AD_new"]) and math.isfinite(exp) and exp > 0) else None,
            "grade": r["grade"], "flags": r["flags"],
        })
    # 经典表内的统计（只用有 exp 的行）
    cl = [c for c in classic if c["Tc_exp"] and c["Tc_exp"] > 0]
    classic_metrics = {
        "Tc_field_new": metrics([c["Tc_field_new"] or 0 for c in cl], [c["Tc_exp"] for c in cl]),
        "Tc_field_AD_new": metrics([c["Tc_field_AD_new"] or 0 for c in cl], [c["Tc_exp"] for c in cl]),
        "Tc_a2f_AD_new": metrics([c["Tc_a2f_AD_new"] or 0 for c in cl], [c["Tc_exp"] for c in cl]),
    }

    # 6) 大偏差（公式级，按 field_new / exp）
    dev = []
    for f, rs in by_formula.items():
        vals = [r["Tc_field_new"] for r in rs if math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0]
        if not vals:
            continue
        pred = statistics.median(vals)
        exp = statistics.median([r["exp_tc_median"] for r in rs if math.isfinite(r["exp_tc_median"])])
        if not (pred > 0 and exp > 0):
            continue
        ratio = pred / exp
        if ratio > 2.0 or ratio < 0.5:
            dev.append({"formula": f, "pred_field": round(pred, 3), "exp": round(exp, 3),
                        "ratio": round(ratio, 3),
                        "jids": [r["jid"] for r in rs],
                        "grades": sorted({r["grade"] for r in rs}),
                        "flags": sorted({r["flags"] for r in rs if r["flags"]})})
    dev.sort(key=lambda x: abs(math.log(max(x["ratio"], 1e-300))), reverse=True)

    out = {
        "formula_level_79": formula_metrics,
        "record_level_csv": record_csv,
        "jid_pairs_74": pair_metrics,
        "clean_A_formula_level": clean_metrics,
        "classic": classic,
        "classic_metrics": classic_metrics,
        "large_deviations": dev[:40],
    }
    OUT.write_text(json.dumps(out, indent=2, ensure_ascii=False))
    # figure: formula-level prediction vs experiment
    xs, ys, labels = [], [], []
    for f, rs in by_formula.items():
        vals = [r["Tc_field_new"] for r in rs if math.isfinite(r["Tc_field_new"]) and r["Tc_field_new"] > 0]
        if vals:
            xs.append(statistics.median([r["exp_tc_median"] for r in rs if math.isfinite(r["exp_tc_median"])]))
            ys.append(statistics.median(vals))
            labels.append(f)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(xs, ys, s=22, alpha=0.75)
    lo = min(min(xs), min(ys)) * 0.6
    hi = max(max(xs), max(ys)) * 1.4
    ax.plot([lo, hi], [lo, hi], "k-", lw=1, label="y = x")
    ax.plot([lo, hi], [0.5 * lo, 0.5 * hi], "k--", lw=0.8, label="factor 2")
    ax.plot([lo, hi], [2 * lo, 2 * hi], "k--", lw=0.8)
    for f in ["B2Mg", "Al", "Nb", "Pb", "Nb3Sn", "V", "Sn", "NZr", "OTi", "MoNiP", "NbRu3", "CNb", "NNb", "SiV3"]:
        if f in labels:
            i = labels.index(f)
            ax.annotate(f, (xs[i], ys[i]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("Experimental Tc (K)")
    ax.set_ylabel("Predicted Tc_field_new (K)")
    ax.set_title("Known superconductors: formula-level prediction vs experiment (n=79)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(ROOT / "ZeroGPU" / "results" / "known_sc_validation.png", dpi=150)
    plt.close(fig)
    print(json.dumps({k: out[k] for k in ("formula_level_79", "jid_pairs_74", "clean_A_formula_level", "classic_metrics")},
                     ensure_ascii=False, indent=2))
    print("\nCLASSIC TABLE")
    for c in classic:
        print(f"{c['name']:7s} {c['jid']:13s} lam={c['lam']:5.2f} w={c['wlog']:5.0f} "
              f"Tc={c['Tc_field_new']} AD={c['Tc_field_AD_new']} a2f={c['Tc_a2f_AD_new']} "
              f"exp={c['Tc_exp']} r={c['ratio_field_exp']} grade={c['grade']} flags={c['flags']}")


if __name__ == "__main__":
    main()
