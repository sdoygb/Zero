#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd051_same_source.py — 同源筛选：泛函/赝势元数据 + 第一批同源子集。

3DSC 每行带 `pseudo_potential_2`（functional/pot_type/labels）；JARVIS EPC
数据没有显式泛函字段（JARVIS-DFT 标准按 PBE 记账，标 C）。

输出 `ZeroGPU/results/zd051_pair_table_same_source.csv` 与
`ZeroGPU/results/zd051_same_source.json`。
"""
from __future__ import annotations

import ast
import csv
import glob
import json
import os
import re
import statistics
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT_CSV = os.path.join(ZERO, "ZeroGPU", "results", "zd051_pair_table_same_source.csv")
OUT_JSON = os.path.join(ZERO, "ZeroGPU", "results", "zd051_same_source.json")


def comp(f):
    if not f:
        return None
    toks = re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", f)
    d = {}
    for el, n in toks:
        if not el:
            continue
        d[el] = d.get(el, 0.0) + (float(n) if n else 1.0)
    return "".join("%s%.1f" % (k, d[k]) for k in sorted(d)) if d else None


def main() -> None:
    pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
    tab = {r["jid"]: r for r in csv.DictReader(open(os.path.join(ZERO, "_staging/批量Tc_全表.csv")))}
    me = {r["jid"]: r for r in json.load(open(os.path.join(
        os.path.dirname(ZERO), "Zero261117", "data", "eliashberg_full.json")))["rows"]}

    rows = []
    for f in glob.glob(os.path.join(os.path.dirname(ZERO), "Zero261117", "data",
                                    "external", "3dsc_*.csv")):
        rows += list(csv.DictReader(open(f)))
    by = {}
    for r in rows:
        c = comp(r.get("formula_sc"))
        if c:
            by.setdefault(c, []).append(r)

    out = []
    for p in pairs:
        cand = by.get(comp(p["formula"]), [])
        funcs, pots, labels = [], [], []
        for r in cand:
            try:
                pp = ast.literal_eval(r.get("pseudo_potential_2") or "{}")
            except (ValueError, SyntaxError):
                pp = {}
            funcs.append(pp.get("functional", ""))
            pots.append(pp.get("pot_type", ""))
            labels.append("+".join(pp.get("labels", [])))
        func = Counter(funcs).most_common(1)[0][0] if funcs else ""
        pot = Counter(pots).most_common(1)[0][0] if pots else ""
        lab = Counter(labels).most_common(1)[0][0] if labels else ""
        m = me.get(p["jid"], {})
        out.append({
            "formula": p["formula"], "jid": p["jid"],
            "Tc_exp": p["Tc_exp"], "lam": p["lam"], "wlog": p["wlog"],
            "mustar": tab.get(p["jid"], {}).get("mustar", ""),
            "Tc_db": p["Tc_db"], "Tc_me": m.get("Tc_full", ""),
            "n_3dsc_rows": len(cand),
            "functional_3dsc": func, "pot_type_3dsc": pot, "pot_labels_3dsc": lab,
            "functional_jarvis": "PBE(C, assumed)",
            "same_source": bool(cand) and func == "PBE" and pot == "paw",
        })
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    funcs = Counter(r["functional_3dsc"] for r in out if r["n_3dsc_rows"])
    pots = Counter(r["pot_type_3dsc"] for r in out if r["n_3dsc_rows"])
    same = [r for r in out if r["same_source"]]
    rs = [r["Tc_me"] / r["Tc_exp"] for r in same
          if r["Tc_me"] and r["Tc_exp"] > 0]
    outj = {
        "meta": {"n_pairs": len(out), "n_with_3dsc": sum(1 for r in out if r["n_3dsc_rows"]),
                 "functional_3dsc": dict(funcs), "pot_type_3dsc": dict(pots),
                 "jarvis_functional": "PBE (C, assumed; JARVIS-DFT standard)"},
        "same_source": {"n": len(same), "me_n": len(rs),
                        "median_me": round(statistics.median(rs), 3) if rs else None,
                        "in_0.5_2": round(sum(1 for x in rs if .5 <= x <= 2) / len(rs), 3) if rs else None,
                        "note": "同源=3DSC PBE/PAW；相身份行级见 Zd049（row_sg_v+ME 0.538）"},
        "cross_source": [{"formula": r["formula"], "functional": r["functional_3dsc"],
                          "pot_type": r["pot_type_3dsc"]}
                         for r in out if r["n_3dsc_rows"] and not r["same_source"]],
    }
    json.dump(outj, open(OUT_JSON, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(outj, ensure_ascii=False, indent=1))
    print("saved", OUT_CSV, OUT_JSON)


if __name__ == "__main__":
    main()
