#!/usr/bin/env python3
"""Zb072 §11.6 的实验 Tc 检验：配对符号检验 + 按化学式分组留出。

数据：_staging/实验Tc_对表.json 的 rows（74 条，74 个不同化学式）。
判据：
 1) 配对：|log(Tc_ours/Tc_exp)| 与 |log(Tc_db/Tc_exp)| 的逐条比较与符号检验；
 2) 分组留出：按 formula 分 5 折，训练折选全局 μ*（Allen–Dynes 网格），测试折报 MAE；
 3) 对照：固定 μ*=0.085 的 MAE。

FAIL＝留出误差大（要报的判定），不是脚本出错。
"""
import json
import math
import os
import random
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = Path(os.environ.get("ZERO_TC_MATCH", ROOT / "_staging/实验Tc_对表.json"))
OUT = Path(os.environ.get("ZERO_TC_OUT", ROOT / "ZeroGPU/results/zb072_tc_exp_holdout.json"))


def ad(lam, wlog, mu):
    den = lam - mu * (1 + 0.62 * lam)
    return 0.0 if den <= 0 else wlog / 1.2 * math.exp(-1.04 * (1 + lam) / den)


def main():
    rows = json.loads(SRC.read_text())["rows"]
    n = len(rows)
    forms = sorted({r["formula"] for r in rows})
    print(f"n={n}，化学式 {len(forms)} 个")

    # 1) 配对比较
    do = [abs(math.log(r["Tc_ours"] / r["Tc_exp"])) for r in rows]
    dd = [abs(math.log(r["Tc_db"] / r["Tc_exp"])) for r in rows]
    better = sum(1 for a, b in zip(do, dd) if a < b)
    p = min(1.0, 2 * sum(math.comb(n, i) for i in range(better, n + 1)) / 2 ** n)
    print(f"ours 更近 {better}/{n}，符号检验 p≈{p:.3f}")
    print(f"中位 |log ratio|：ours {statistics.median(do):.4f}，db {statistics.median(dd):.4f}")

    # 2) 固定 μ*=0.085 的 MAE（对照）
    mae085 = sum(abs(ad(r["lam"], r["wlog"], 0.085) - r["Tc_exp"]) for r in rows) / n
    print(f"固定 μ*=0.085：MAE={mae085:.3f} K")

    # 3) 按化学式分组留出
    random.seed(0)
    random.shuffle(forms)
    K = 5
    folds = [set(forms[i::K]) for i in range(K)]
    grid = [0.05 + 0.005 * i for i in range(21)]
    details = []
    for f in folds:
        tr = [r for r in rows if r["formula"] not in f]
        te = [r for r in rows if r["formula"] in f]
        if not tr or not te:
            continue
        best = min(grid, key=lambda mu: sum(abs(ad(r["lam"], r["wlog"], mu) - r["Tc_exp"]) for r in tr))
        mae = sum(abs(ad(r["lam"], r["wlog"], best) - r["Tc_exp"]) for r in te) / len(te)
        details.append(dict(mu=best, mae=mae, n=len(te)))
        print(f"  fold μ*={best:.3f}  test MAE={mae:.3f} K  n={len(te)}")

    out = dict(n=n, n_formulas=len(forms), ours_better=better, sign_p=p,
               median_abs_log_ours=statistics.median(do), median_abs_log_db=statistics.median(dd),
               mae_fixed_mu085=mae085,
               group_kfold=dict(folds=details, mean_mae=statistics.mean(d["mae"] for d in details)))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2))
    print(f"落盘 {OUT}")


if __name__ == "__main__":
    main()
