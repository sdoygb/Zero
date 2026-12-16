#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd040_tier_recall.py — λ 分档作为 Tc 筛查器的召回与预算。

做三件事：
  1. 复跑 `_staging/材料筛选_λ分档_20261106.py` 的留一化学式预测（λ_hat）；
  2. 对 λ 阈值（0.8/2/5）与 Tc 阈值（20/25/30 K）算分档的精度/召回；
  3. 算 top-k 召回、门后预算（$10^3$ CPU·h/条 DFPT）。

输出 `ZeroGPU/results/zd040_tier_recall.json`。
口径：Tc 用分档模型自带的 AD（μ*=0.085）；λ 分档高 = λ_hat > 0.8。
"""
from __future__ import annotations

import importlib.util
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd040_tier_recall.json")
TIER = os.path.join(ZERO, "_staging", "材料筛选_λ分档_20261106.py")


def load_tier():
    spec = importlib.util.spec_from_file_location("tier", TIER)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def loo(m):
    rows = m.build_rows()
    n = len(rows)
    Y = np.log([r["lam"] for r in rows])
    X, _ = m.design(rows)
    groups = [r["formula"] for r in rows]
    pred = np.zeros(n)
    for g in sorted(set(groups)):
        te = np.array([i for i, x in enumerate(groups) if x == g])
        tr = np.array([i for i, x in enumerate(groups) if x != g])
        pred[te] = m.predict(m.fit(X[tr], Y[tr]), X[te])
    lam = np.array([r["lam"] for r in rows])
    w = np.array([r["wlog"] for r in rows])
    return rows, lam, w, pred


def main() -> None:
    m = load_tier()
    rows, lam, w, pred = loo(m)
    n = len(rows)
    tc = np.array([m.AD(l, ww, 0.085) for l, ww in zip(lam, w)])
    tch = np.array([m.AD(l, ww, 0.085) for l, ww in zip(pred, w)])
    hi = pred > 0.8

    lam_rows = []
    for t in (0.8, 2.0, 5.0):
        pos = lam >= t
        tp = int(np.sum(hi & pos))
        lam_rows.append({
            "threshold": t, "base": round(float(pos.mean()), 4),
            "tier_high_n": int(hi.sum()), "TP": tp,
            "precision": round(tp / max(int(hi.sum()), 1), 4),
            "recall": round(tp / max(int(pos.sum()), 1), 4),
        })

    tc_rows = []
    for t in (20.0, 25.0, 30.0):
        pos = tc >= t
        tp = int(np.sum(hi & pos))
        tc_rows.append({
            "threshold": t, "positives": int(pos.sum()),
            "TP": tp,
            "precision": round(tp / max(int(hi.sum()), 1), 4),
            "recall": round(tp / max(int(pos.sum()), 1), 4),
        })

    topk = []
    for k in (10, 20, 50):
        top = np.argsort(-tc)[:k]
        topp = np.argsort(-tch)[:k]
        topk.append({
            "k": k,
            "tier_high": int(np.sum(pred[top] > 0.8)),
            "overlap_pred_topk": len(set(top.tolist()) & set(topp.tolist())),
        })

    top10 = []
    for i in np.argsort(-tc)[:10]:
        top10.append({"formula": rows[i]["formula"], "lam": round(float(lam[i]), 3),
                      "lam_hat": round(float(pred[i]), 3), "wlog_K": round(float(w[i]), 1),
                      "Tc": round(float(tc[i]), 1), "Tc_hat": round(float(tch[i]), 1)})

    # 门后预算：T=30 K，最弱门 w >= 670*(30/300)=67 K（Zd039，Λ=8）
    gate_rows = []
    for t in (30.0, 40.0, 77.0):
        wg = 670.0 * t / 300.0
        g = w >= wg
        pos = tc >= t
        gate_rows.append({
            "T": t, "w_gate_K": round(wg, 1), "kept": int(g.sum()),
            "positives": int(pos.sum()),
            "dfpt_per_positive": round(float(g.sum()) / max(int(pos.sum()), 1), 1),
            "recall": round(float(np.sum(g & pos)) / max(int(pos.sum()), 1), 3),
        })

    wedge = {
        "corr_true": round(float(np.corrcoef(np.log(w), np.log(lam))[0, 1]), 4),
        "corr_pred": round(float(np.corrcoef(np.log(w), np.log(pred))[0, 1]), 4),
        "high_omega": [],
    }
    for lo in (300.0, 500.0, 700.0):
        s = w >= lo
        wedge["high_omega"].append({
            "w_min": lo, "n": int(s.sum()),
            "lam_true_median": round(float(np.median(lam[s])), 3) if s.any() else None,
            "lam_hat_median": round(float(np.median(pred[s])), 3) if s.any() else None,
            "frac_pred_high": round(float(np.mean(pred[s] > 0.8)), 3) if s.any() else None,
        })

    out = {
        "meta": {"n": n, "mu": 0.085, "tier_high": 0.8,
                 "source": "材料筛选_λ分档_20261106.py (LOO by element set)",
                 "dfpt_cpu_h": 1000},
        "wedge": wedge,
        "ln_corr_tc": round(float(np.corrcoef(np.log(tc + 1e-9), np.log(tch + 1e-9))[0, 1]), 4),
        "lam": lam_rows, "tc": tc_rows, "topk": topk, "top10": top10,
        "gate": gate_rows,
    }
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
