#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""external_exp_table_check.py — 用外部实验 (λ, ω_log) 表检验 Tc 链。

输入：arXiv:2407.12922 表（Experimental Materials 部分）的 λ、ω_log、Tc；
      JARVIS 结构给出的 μ*（按 jid，缺失时 μ*=0.10）。
输出：ZeroGPU/results/external_exp_table_check.json
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCREEN = ROOT / "_staging" / "超导筛选_20261214" / "screen_results_fixed.csv"
OUT = ROOT / "ZeroGPU" / "results" / "external_exp_table_check.json"

ROWS = [
    ("Nb", "JVASP-934", 0.82, 163.0, 9.2, "main table, range low"),
    ("Nb", "JVASP-934", 1.05, 163.0, 9.2, "main table, range high"),
    ("Nb(supp)", "JVASP-934", 1.05, 229.0, 9.2, "supplementary table"),
    ("Nb3Sn", "JVASP-19668", 1.7, 142.0, 17.9, "main+supp table, range low"),
    ("Nb3Sn", "JVASP-19668", 1.8, 142.0, 17.9, "main table, range high"),
    ("MgB2", "JVASP-19821", 0.87, 680.0, 40.0, "main+supp table"),
    ("V", "JVASP-14837", 0.83, 330.0, 5.4, "supplementary table; Tc ref 5.4 K"),
    ("Sn", "JVASP-14601", 0.72, 165.0, 3.72, "supplementary table; Tc ref 3.72 K"),
    ("Ta", "JVASP-1014", 0.73, 213.0, 4.47, "supplementary table; Tc ref 4.47 K"),
    ("Hg", None, 1.3, 86.0, 4.2, "main+supp table, range mid"),
    ("Ga(am)", None, 2.25, 62.0, 8.6, "amorphous Ga"),
    ("Pb(am)", None, 1.91, 35.0, 7.2, "amorphous Pb"),
    ("Bi(am)", None, 2.2, 42.0, 6.1, "main table range mid"),
    ("H3S", None, 1.84, 1078.0, 190.0, "hydride 157 GPa"),
    ("LaH10", None, 2.06, 1340.0, 245.0, "hydride 214 GPa"),
    ("YH6", None, 1.71, 1333.0, 224.0, "hydride 165 GPa"),
]


def tc(lam, w, mu):
    den = lam - mu * (1 + 0.62 * lam)
    if den <= 0:
        return float("nan")
    return w / 1.2 * math.exp(-1.04 * (1 + lam) / den)


def main():
    screen = {r["jid"]: r for r in csv.DictReader(open(SCREEN, encoding="utf-8"))}
    out = []
    for name, jid, lam, w, exp, note in ROWS:
        mu = 0.10
        mu_src = "default"
        if jid and jid in screen:
            try:
                mu = float(screen[jid]["mu_star"])
                mu_src = f"JARVIS {jid}"
            except (KeyError, ValueError, TypeError):
                pass
        p = tc(lam, w, mu)
        # JARVIS input comparison if available
        jinfo = None
        if jid and jid in screen:
            r = screen[jid]
            jlam = float(r["lam_field"])
            jw = float(r["wlog_field"])
            jmu = float(r["mu_star"])
            jp = tc(jlam, jw, jmu) if (jlam > 0 and jw > 0) else float("nan")
            jinfo = {"jid": jid, "lam": jlam, "wlog": jw, "mu_star": jmu,
                     "Tc_pred": round(jp, 3) if math.isfinite(jp) else None}
        out.append({
            "name": name, "note": note, "lam_exp": lam, "wlog_exp": w, "Tc_exp": exp,
            "mu_star": round(mu, 4), "mu_source": mu_src,
            "Tc_pred_exp_input": round(p, 3), "ratio": round(p / exp, 3),
            "jarvis_input": jinfo,
        })
    json.dump({"rows": out}, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    for r in out:
        print(f"{r['name']:7s} lam={r['lam_exp']:4.2f} w={r['wlog_exp']:5.0f} mu*={r['mu_star']:.3f} "
              f"pred={r['Tc_pred_exp_input']:7.2f} exp={r['Tc_exp']:6.1f} ratio={r['ratio']:5.2f} "
              f"JARVIS={r['jarvis_input']}")
    print("saved", OUT)


if __name__ == "__main__":
    main()
