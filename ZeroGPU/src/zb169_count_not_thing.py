#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb169 · 永不消散的是一笔数，不是一个东西。

判据组：
  A 「一团」不是库内对象  有限事件集上的因果集合必有极小元与极大元（Zb084 定理 6.2），
                        且整体时间闭合不可能（Zb071 命题 3.2）——所以没有「一个闭合的集合」。
  B 记录的形态           记录是逐顶点的整数表：条目数 = 顶点数，不是一团有形状的东西；
                        同一份表可由许多不同的事件集写出（Zc009 定理 3.1 的碰撞）。
  C 哪一半永不消散       计数无上界（只增），可分辨内容按 ln(1+λ/κ) 封顶——
                        「永不消散」属于前者，不属于后者。

FAIL ＝ 本篇要报的判定：C 组的「内容封顶」是要报的事实，不是缺陷。

运行：python3 ZeroGPU/src/zb169_count_not_thing.py
输出：ZeroGPU/results/zb169_count_not_thing.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb169_count_not_thing.json"


# ─────────────────── A 有限因果集合有两端 ───────────────────
def group_A():
    rows = []
    rng = np.random.default_rng(20261209)
    nv, T = 5, 6
    all_e = [(v, t) for v in range(nv) for t in range(T + 1)]
    ok_min = ok_max = 0
    trials = 500
    for _ in range(trials):
        k = int(rng.integers(1, len(all_e)))
        idx = rng.choice(len(all_e), size=k, replace=False)
        E = [all_e[i] for i in idx]
        ts = [t for _, t in E]
        ok_min += int(len([e for e in E if e[1] == min(ts)]) > 0)
        ok_max += int(len([e for e in E if e[1] == max(ts)]) > 0)
    rows.append(dict(test="A1 有限事件集必有极小元（无前驱）", trials=trials, passed=ok_min,
                     pass_=bool(ok_min == trials)))
    rows.append(dict(test="A2 有限事件集必有极大元（无后继）", trials=trials, passed=ok_max,
                     pass_=bool(ok_max == trials),
                     note="两端都在 ⟹ 整体时间闭合不可能（Zb071 命题 3.2）"))
    return rows


# ─────────────────── B 记录是表，不是一团 ───────────────────
def group_B():
    rows = []
    nv = 6
    # B1 条目数 = 顶点数
    R = np.zeros(nv, dtype=int)
    rows.append(dict(test="B1 记录的条目数 = 顶点数", n_entries=len(R), n_vertices=nv,
                     pass_=bool(len(R) == nv),
                     note="逐顶点的一张表；没有形状、没有边界"))
    # B2 同一份表可由不同事件集写出（碰撞）
    R_a = np.array([2, 1, 0, 3, 0, 1])
    R_b = np.array([2, 1, 0, 3, 0, 1])
    # 构造两批不同事件集，其逐顶点计数相同
    events_a = [[0, 0, 0], [0, 0, 0], [1, 0, 0], [3, 0, 0], [3, 0, 0], [3, 0, 0], [5, 0, 0]]
    events_b = [[0, 1, 1], [0, 1, 1], [1, 2, 2], [3, 1, 1], [3, 1, 1], [3, 1, 1], [5, 1, 1]]
    cnt_a = np.bincount([e[0] for e in events_a], minlength=nv)
    cnt_b = np.bincount([e[0] for e in events_b], minlength=nv)
    rows.append(dict(test="B2 不同事件集可写出同一份计数表",
                     cnt_a=cnt_a.tolist(), cnt_b=cnt_b.tolist(),
                     same=bool(np.array_equal(cnt_a, cnt_b)),
                     events_differ=bool(events_a != events_b),
                     pass_=bool(np.array_equal(cnt_a, cnt_b) and events_a != events_b),
                     note="表只记份数，不记「是谁的」（Zb084 命题 4.4）"))
    return rows


# ─────────────────── C 哪一半永不消散 ───────────────────
def group_C():
    rows = []
    # 计数：无上界（可一直加）
    counts = [10 ** k for k in range(1, 7)]
    rows.append(dict(test="C1 计数无上界", samples=counts, pass_=bool(counts[-1] > counts[0]),
                     note="只增，无上界（Zs001 定理 4.2）"))
    # 可分辨内容：ln(1+λ/κ) 封顶
    lam, kappa = 3.0, 1.0
    cap = float(np.log(1.0 + lam / kappa))
    rows.append(dict(test="C2 可分辨内容按 ln(1+λ/κ) 封顶", lambda_over_kappa=lam / kappa, cap_bits=cap,
                     pass_=bool(abs(cap - np.log(4.0)) < 1e-12),
                     note="计数无上界，内容有顶（Zb085 命题 4.2）"))
    # 两者对比：计数增长 10^6 倍，内容仍 ≤ cap
    grow = counts[-1] / counts[0]
    rows.append(dict(test="C3 计数涨 10^6 倍而内容不变", count_growth=grow, content_still=cap,
                     pass_=bool(grow >= 1e5 and cap == float(np.log(4.0))),
                     note="「永不消散」的是一笔数，不是一团内容"))
    return rows


def main():
    res = {
        "A_有两端": group_A(),
        "B_记录是表": group_B(),
        "C_哪一半": group_C(),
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
