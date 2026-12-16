#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd054_selected_q.py — 参照 Zc064/Zc072 的 FCI 降本，把 DFPT λ 的 q 选择做成成本-误差曲线。

读取 BMo 4x4x4、2x2x2 q 网格的 8 个 elph 文件，算每个 q 的 λ_q；
按 λ_q 排序（oracle）与按最低声子频率排序（盲选），给部分和与相对误差；
并做 q 星/不可约 q 的对称归并。输出 `ZeroGPU/results/zd054_selected_q.json`。
"""
from __future__ import annotations

import json
import os
import re
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
D = os.path.join(ZERO, "ZeroGPU", "dft_inputs", "BMo", "qe", "quick4")
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd054_selected_q.json")
NQ = 8


def parse(f):
    lines = open(f).read().splitlines()
    q = [float(x) for x in lines[0].split()[:3]]
    lam = [float(m.group(1)) for l in lines if (m := re.search(r"lambda\(\s*\d+\)=\s*([-\d.]+)", l))]
    # omega^2 in the next 2-3 lines after the header; take positive values
    w2 = []
    for l in lines[1:4]:
        try:
            w2 += [float(x) for x in l.split()]
        except ValueError:
            pass
    w = np.sqrt([x for x in w2 if x > 0])
    return q, lam, (float(w.min()) if len(w) else float("nan"))


qs, lams, wmins = [], [], []
for i in range(NQ):
    q, lam, wmin = parse(os.path.join(D, f"BMo.dyn{i}.elph.1"))
    qs.append(q); lams.append(sum(lam)); wmins.append(wmin)
qs = np.array(qs); lams = np.array(lams)
w = 1.0 / NQ
full = float((lams * w).sum())

# oracle: sort by lambda_q descending; blind: sort by min phonon frequency ascending
order_oracle = np.argsort(-lams)
order_blind = np.argsort(wmins)


def curve(order):
    out, s = [], 0.0
    for k in order:
        s += lams[k] * w
        out.append(round(s / full, 4))
    return out


# symmetry star: q and -q, plus the mirror y; group by |q| set
def key(q):
    return tuple(np.round(np.abs(q), 3))


groups = {}
for i, q in enumerate(qs):
    groups.setdefault(key(q), []).append(i)
irr = list(groups.values())
star_w = [len(g) for g in irr]
irr_lam = [sum(lams[i] for i in g) / len(g) for g in irr]

out = {
    "meta": {"nq": NQ, "full_lambda": round(full, 5),
             "eps": "lambda_q = sum_mu lambda_{q,mu}; weight 1/8"},
    "per_q": [{"i": i, "q": [round(x, 4) for x in qs[i]], "lambda_q": round(float(lams[i]), 4),
               "wmin_THz": round(float(wmins[i]), 3)} for i in range(NQ)],
    "oracle_order": [int(i) for i in order_oracle],
    "oracle_partial": curve(order_oracle),
    "blind_order": [int(i) for i in order_blind],
    "blind_partial": curve(order_blind),
    "symmetry": {"groups": [[int(i) for i in g] for g in irr], "star_weights": star_w,
                 "lambda_irr": [round(float(x), 4) for x in irr_lam]},
    "gamma_only": {"lambda_gamma": round(float(lams[0]), 4),
                   "ratio_full_over_gamma": round(full / lams[0], 4) if lams[0] else None},
}
json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
