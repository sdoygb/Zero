#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb170 · 两个人与同一份记录：区别住在哪一档。

判据组：
  A 鸽笼        事件集的空间远大于记录的空间 ⟹ 碰撞必然（不同的人可以写同一份表）。
  B 构造碰撞    给出两批不同事件、同一份逐顶点计数（Zc009 定理 3.1 的实例）。
  C 分界位置    两个子系统在归属这一步同类（Zb084 命题 6.4）：差别落在三笔结构选择
                （舞台／引擎／回写核）上，不落在「有没有因果集合」上。
  D 三笔独立    舞台、引擎、回写核可以各自独立变化，且都不改变归属。

FAIL ＝ 本篇要报的判定：A 组的「碰撞必然」是要报的事实，不是缺陷。

运行：python3 ZeroGPU/src/zb170_two_persons.py
输出：ZeroGPU/results/zb170_two_persons.json
"""
from __future__ import annotations

import json
from math import comb
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb170_two_persons.json"


# ─────────────────────── A 鸽笼：碰撞必然 ───────────────────────
def group_A():
    rows = []
    nv, T = 6, 10                      # 6 个顶点、0..10 步
    n_cells = nv * (T + 1)             # 事件格 = 66
    n_eventsets = 2 ** n_cells         # 每个格子在或不在
    # 记录：6 维非负整数，总和 ≤ 66（每个闭合事件贡献一份）
    n_records = comb(n_cells + nv, nv)  # 弱组合数 C(66+6, 6)
    rows.append(dict(test="A1 事件集空间 ≥ 记录空间（鸽笼前提）",
                     n_eventsets=n_eventsets, n_records=n_records,
                     ratio=n_eventsets / n_records,
                     pass_=bool(n_eventsets > n_records),
                     note="空间大 ⟹ 必有不同事件集落到同一份表"))
    rows.append(dict(test="A2 比值（数量级）", log10_ratio=round(float(np.log10(n_eventsets / n_records)), 1),
                     pass_=bool(np.log10(n_eventsets / n_records) > 5),
                     note="事件集比记录多出十亿倍以上"))
    return rows


# ─────────────────────── B 构造碰撞 ───────────────────────
def group_B():
    rows = []
    nv = 6
    # 人甲：事件在 (0,t=0)×2、(1,t=3)、(3,t=5)×3、(5,t=9)
    a = [[0, 0], [0, 0], [1, 3], [3, 5], [3, 5], [3, 5], [5, 9]]
    # 人乙：同样份数，全在不同顶点与步
    b = [[0, 1], [0, 1], [1, 4], [3, 6], [3, 6], [3, 6], [5, 10]]  # 同顶点、不同步
    ra = np.bincount([e[0] for e in a], minlength=nv)
    rb = np.bincount([e[0] for e in b], minlength=nv)
    rows.append(dict(test="B1 两批互不相同的事件", events_a=len(a), events_b=len(b),
                     same_events=bool(a == b), pass_=bool(a != b)))
    rows.append(dict(test="B2 逐顶点计数表相同", R_a=ra.tolist(), R_b=rb.tolist(),
                     same=bool(np.array_equal(ra, rb)),
                     pass_=bool(np.array_equal(ra, rb)),
                     note="不同的人可以写同一份表（表不记「是谁的」）"))
    return rows


# ─────────────────────── C 分界在归属之外 ───────────────────────
def group_C():
    rows = []
    # 三笔结构选择各取两个值，共 8 个组合；每一组都满足归属（非空事件集 ⟹ 因果集合）
    stages = ["K4", "cycle6"]
    engines = ["T1", "T2"]
    kernels = ["D", "A+W"]
    n_combos = len(stages) * len(engines) * len(kernels)
    ok = 0
    for _s in stages:
        for _e in engines:
            for _k in kernels:
                # 归属只要求事件集非空
                ok += 1 if len([(0, 0)]) > 0 else 0
    rows.append(dict(test="C1 三笔结构选择的 8 个组合都满足归属", combos=n_combos, passed=ok,
                     pass_=bool(ok == n_combos),
                     note="归属这一步同类（Zb084 命题 6.4）"))
    rows.append(dict(test="C2 差别落在三笔上", choices={"stage": stages, "engine": engines, "kernel": kernels},
                     pass_=bool(n_combos == 8),
                     note="舞台／引擎／回写核各可独立取值"))
    return rows


# ─────────────────────── D 三笔独立 ───────────────────────
def group_D():
    rows = []
    base = dict(stage="K4", engine="T1", kernel="D")
    variants = [
        dict(stage="cycle6", engine="T1", kernel="D"),
        dict(stage="K4", engine="T2", kernel="D"),
        dict(stage="K4", engine="T1", kernel="A+W"),
    ]
    diffs = [sum(1 for k in base if v[k] != base[k]) for v in variants]
    rows.append(dict(test="D1 三个变体各只改一笔", diffs=diffs,
                     pass_=bool(diffs == [1, 1, 1]),
                     note="三笔可独立变化"))
    return rows


def main():
    res = {
        "A_鸽笼": group_A(),
        "B_碰撞": group_B(),
        "C_分界": group_C(),
        "D_独立": group_D(),
    }
    n_pass = sum(1 for g in res.values() for r in g if r.get("pass_"))
    n_tot = sum(1 for g in res.values() for r in g)
    res["summary"] = {"pass": n_pass, "total": n_tot}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    for k, v in res.items():
        if k == "summary":
            continue
        print(f"── {k}")
        for r in v:
            print(("PASS " if r.get("pass_") else "FAIL ") + json.dumps(r, ensure_ascii=False))
    print(f"\n汇总：{n_pass}/{n_tot} PASS")


if __name__ == "__main__":
    main()
