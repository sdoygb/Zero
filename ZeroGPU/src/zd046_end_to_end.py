#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd046_end_to_end.py — 筛查栈的端到端跑：库存、候选清单、前瞻验证。

库存：JARVIS 1058（`_staging/批量Tc_全表.csv`）＋ MP 7678（`_staging/MP_声子_分档_全表.csv`）。
口径：完整 AD（Zd039 的 `tc_ad`），μ*=0.10（JARVIS 用表值），r=1.00/1.17 两端。
验证：`_staging/实验Tc_匹配.json` 的 74 对实测（jid 对齐），报 top-k 命中与比值。

输出：
  · `ZeroGPU/results/zd046_end_to_end.json`
  · `ZeroGPU/results/zd046_candidates.csv`（前 100 条）
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from zd039_window_ad import tc_ad  # noqa: E402

OUT_JSON = os.path.join(ZERO, "ZeroGPU", "results", "zd046_end_to_end.json")
OUT_CSV = os.path.join(ZERO, "ZeroGPU", "results", "zd046_candidates.csv")


def main() -> None:
    jarvis = list(csv.DictReader(open(os.path.join(ZERO, "_staging/批量Tc_全表.csv"))))
    mp = list(csv.DictReader(open(os.path.join(ZERO, "_staging/MP_声子_分档_全表.csv"))))
    pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
    pexp = {p["jid"]: p["Tc_exp"] for p in pairs}

    rows = []
    for r in jarvis:
        try:
            lam = float(r["lam"]); w = float(r["wlog_K"]); ms = float(r.get("mustar", 0.10))
        except (KeyError, ValueError):
            continue
        hi = tc_ad(lam, w, ms, 1.17); lo = tc_ad(lam, w, ms, 1.00)
        if not (math.isfinite(hi) and math.isfinite(lo)):
            continue
        rows.append({"source": "JARVIS", "id": r["jid"], "formula": r["formula"],
                     "lam": lam, "wlog": w, "Tc_high": hi, "Tc_low": lo,
                     "tier": "", "Tc_exp": pexp.get(r["jid"])})

    for r in mp:
        try:
            lam = float(r["lam"]); w = float(r["wlog_K"])
        except (KeyError, ValueError):
            continue
        hi = tc_ad(lam, w, 0.10, 1.17); lo = tc_ad(lam, w, 0.10, 1.00)
        if not (math.isfinite(hi) and math.isfinite(lo)):
            continue
        rows.append({"source": "MP", "id": r["mpid"], "formula": r["formula"],
                     "lam": lam, "wlog": w, "Tc_high": hi, "Tc_low": lo,
                     "tier": r.get("tier", ""), "Tc_exp": None})

    rows.sort(key=lambda x: -x["Tc_high"])
    for i, r in enumerate(rows, 1):
        r["rank"] = i

    gate = {str(t): sum(1 for r in rows if r["Tc_high"] >= t) for t in (20, 30, 40, 77, 100, 300)}
    top10 = [{"rank": r["rank"], "source": r["source"], "formula": r["formula"],
              "lam": round(r["lam"], 4), "wlog": round(r["wlog"], 1),
              "Tc_high": round(r["Tc_high"], 2), "Tc_exp": r["Tc_exp"]} for r in rows[:10]]

    measured = [r for r in rows if r["Tc_exp"] is not None and r["Tc_exp"] >= 10]
    topk = {}
    for k in (5, 10, 20, 30, 50, 100):
        hits = [r for r in rows[:k] if r["Tc_exp"] is not None and r["Tc_exp"] >= 10]
        topk[str(k)] = {"hits": len(hits), "precision": round(len(hits) / k, 3),
                        "recall": round(len(hits) / len(measured), 3),
                        "formulas": [r["formula"] for r in hits]}

    # 74 对：Tc_db / Tc_exp 与 Tc_high / Tc_exp
    jid_row = {r["id"]: r for r in rows if r["source"] == "JARVIS"}
    ratios_tab, ratios_high = [], []
    for p in pairs:
        if p["Tc_exp"] <= 0:
            continue
        ratios_tab.append(p["Tc_db"] / p["Tc_exp"])
        r = jid_row.get(p["jid"])
        if r is not None:
            ratios_high.append(r["Tc_high"] / p["Tc_exp"])

    def stats(xs):
        xs = sorted(xs)
        n = len(xs)
        med = xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])
        return {"n": n, "median": round(med, 3),
                "frac_in_0.5_2": round(sum(1 for x in xs if 0.5 <= x <= 2.0) / n, 3)}

    out = {
        "meta": {"mu": 0.10, "r_high": 1.17, "r_low": 1.00,
                 "source": "JARVIS 1058 + MP 7678; pairs 实验Tc_匹配.json"},
        "counts": {"jarvis": sum(1 for r in rows if r["source"] == "JARVIS"),
                   "mp": sum(1 for r in rows if r["source"] == "MP"),
                   "total": len(rows),
                   "max_Tc_high": round(max(r["Tc_high"] for r in rows), 2)},
        "gate": gate,
        "top10": top10,
        "topk_measured": topk,
        "pair_stats": {"ratio_table": stats(ratios_tab), "ratio_high": stats(ratios_high)},
        "measured_ranks": [{"formula": r["formula"], "Tc_exp": r["Tc_exp"],
                            "rank": r["rank"], "Tc_high": round(r["Tc_high"], 2)}
                           for r in sorted(measured, key=lambda x: -x["Tc_exp"])],
    }
    json.dump(out, open(OUT_JSON, "w"), ensure_ascii=False, indent=1)

    with open(OUT_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["rank", "source", "id", "formula", "lam", "wlog_K",
                    "Tc_low_K", "Tc_high_K", "tier", "Tc_exp_K", "confidence"])
        for r in rows[:100]:
            conf = "B" if r["Tc_exp"] is not None else "C"
            w.writerow([r["rank"], r["source"], r["id"], r["formula"],
                        round(r["lam"], 4), round(r["wlog"], 1),
                        round(r["Tc_low"], 3), round(r["Tc_high"], 3),
                        r["tier"], r["Tc_exp"] if r["Tc_exp"] is not None else "", conf])

    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT_JSON, OUT_CSV)


if __name__ == "__main__":
    main()
