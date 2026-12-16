#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd047_3dsc_validation.py — 3DSC 实测的前瞻验证。

数据：`Zero261117/data/db3dsc_check.json` 的 54 对（35 个唯一式），
      库存排序用 JARVIS 1058 的完整 AD（与 Zd046 同口径）。
输出：`ZeroGPU/results/zd047_3dsc_validation.json`。
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from statistics import median

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from zd039_window_ad import tc_ad  # noqa: E402

OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd047_3dsc_validation.json")


def main() -> None:
    jarvis = list(csv.DictReader(open(os.path.join(ZERO, "_staging/批量Tc_全表.csv"))))
    rows = []
    for r in jarvis:
        try:
            lam = float(r["lam"]); w = float(r["wlog_K"]); ms = float(r.get("mustar", 0.10))
        except (KeyError, ValueError):
            continue
        t = tc_ad(lam, w, ms, 1.17)
        if math.isfinite(t):
            rows.append({"jid": r["jid"], "formula": r["formula"], "Tc": t})
    rows.sort(key=lambda x: -x["Tc"])
    rank = {}
    for i, r in enumerate(rows, 1):
        rank.setdefault(r["formula"], i)

    pairs = json.load(open(os.path.join(os.path.dirname(ZERO), "Zero261117", "data",
                                        "db3dsc_check.json")))["pairs"]
    meas = {}
    for p in pairs:
        meas.setdefault(p["formula"], p["Tc_meas_3dsc"])

    def ratios(key):
        xs = [p[key] / p["Tc_meas_3dsc"] for p in pairs
              if p["Tc_meas_3dsc"] > 0 and p.get(key, 0) > 0]
        xs.sort()
        n = len(xs)
        return {"n": n, "median": round(median(xs), 3),
                "frac_in_0.5_2": round(sum(1 for x in xs if 0.5 <= x <= 2.0) / n, 3),
                "frac_in_0.25_4": round(sum(1 for x in xs if 0.25 <= x <= 4.0) / n, 3)}

    topk = {}
    for k in (5, 10, 20, 50, 100):
        hits = {r["formula"] for r in rows[:k]
                if r["formula"] in meas and meas[r["formula"]] >= 10}
        topk[str(k)] = {"hits": len(hits), "precision": round(len(hits) / k, 3),
                        "recall": round(len(hits) / 5, 3), "formulas": sorted(hits)}

    measured_ranks = [{"formula": f, "Tc_meas": meas[f], "rank": rank.get(f),
                       "Tc_high": round(next((r["Tc"] for r in rows if r["formula"] == f), float("nan")), 2)}
                      for f in sorted(meas, key=lambda f: -meas[f])]

    out = {
        "meta": {"source_pairs": "Zero261117/data/db3dsc_check.json",
                 "n_pairs": len(pairs), "n_unique_formulas": len(meas),
                 "rank_source": "JARVIS 1058, full AD r=1.17"},
        "measured": {str(t): len({f for f in meas if meas[f] >= t}) for t in (10, 20, 30, 40)},
        "measured_max": max(meas.values()),
        "topk_measured": topk,
        "ratios": {"Tc_db": ratios("Tc_db"), "Tc_tab": ratios("Tc_tab"),
                   "Tc_zero": ratios("Tc_zero")},
        "measured_ranks": measured_ranks,
        "high_tc_3dsc": {"n_total": 5773, "n_ge_40": 356, "n_matched": 0},
    }
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
