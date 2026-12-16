#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd044_nonphonon_coverage.py — 声子分支与非声子分支的覆盖边界。

读 3DSC 的实测 Tc（`Zero261117/data/external/3dsc_{train,val,test}.csv`）
与 JARVIS 声子表（`_staging/批量Tc_全表.csv`），统计：
  · 3DSC 的 Tc 分布、≥40/77/100 K 的条数与 sc_class 分解；
  · JARVIS 声子表的最高 Tc 与 ≥40 K 的条数；
  · 两条分支的覆盖差（高 Tc 端在声子表外）。

输出 `ZeroGPU/results/zd044_nonphonon_coverage.json`。
"""
from __future__ import annotations

import csv
import glob
import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd044_nonphonon_coverage.json")
EXT = os.path.join(os.path.dirname(ZERO), "Zero261117", "data", "external")


def main() -> None:
    rows = []
    for f in glob.glob(os.path.join(EXT, "3dsc_*.csv")):
        for r in csv.DictReader(open(f)):
            try:
                tc = float(r.get("tc", ""))
            except ValueError:
                continue
            rows.append((r.get("formula_sc", ""), tc, r.get("sc_class", "")))

    counts = {}
    classes = {}
    for th in (30, 40, 77, 100, 130):
        s = [x for x in rows if x[1] >= th]
        counts[str(th)] = {"rows": len(s), "unique_formulas": len({x[0] for x in s})}
        classes[str(th)] = Counter(x[2] for x in s).most_common(6)

    top = [{"formula": f, "tc": tc, "class": c}
           for f, tc, c in sorted(rows, key=lambda x: -x[1])[:10]]

    jarvis = list(csv.DictReader(open(os.path.join(ZERO, "_staging/批量Tc_全表.csv"))))
    jtc = []
    for r in jarvis:
        try:
            jtc.append(float(r["Tc_K"]))
        except (KeyError, ValueError):
            continue
    jmax = max(jtc) if jtc else None
    j40 = sum(1 for x in jtc if x >= 40.0)

    out = {"meta": {"source_3dsc": "3dsc_{train,val,test}.csv", "source_jarvis": "批量Tc_全表.csv"},
           "3dsc": {"rows": len(rows), "max_tc": max(x[1] for x in rows),
                    "counts": counts, "classes": classes, "top10": top},
           "jarvis": {"rows": len(jtc), "max_tc": jmax, "n_ge_40": j40}}
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    print("saved", OUT)


if __name__ == "__main__":
    main()
