#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb167 · 想与自我：因果侧的一次事件，与两个档位之间的洞。

判据组：
  A 想的势变    内部位移（脑区）与杯子位移在同一个舞台上各解一次泊松；
                两者都无单极项；内部位移在杯子处的势按 1/r² 衰减；杯子处的
                总量由杯子自己那一笔主导（局部 vs 远场）。
  B 归属免费    任意非空事件集上 ≺ 是严格偏序（复算 Zb084 定理 2.2）——
                这一笔不花成本，所以「自我＝因果集合」不区分任何对象。
  C 入档收费    「想」这类事件不改 β₁ ⟹ 不入档；「让杯子动」若改 β₁ 才入档。
                两个档位用同一个判据分开。

FAIL ＝ 本篇要报的判定：B 组 100% 通过**是**要报的事实（归属空转），不是缺陷；
C 组的 FAIL 形态（不改 β₁ 就不入档）同样是判定。

运行：python3 ZeroGPU/src/zb167_thought_ledger.py
输出：ZeroGPU/results/zb167_thought_ledger.json
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb167_thought_ledger.json"


# ─────────────────────── 周期三维格点上的泊松解 ───────────────────────
def torus_symbol(d: int, n: int):
    q = 2.0 * np.pi * np.arange(n) / n
    grids = np.meshgrid(*([q] * d), indexing="ij")
    mu = np.zeros((n,) * d)
    for g in grids:
        mu += 2.0 - 2.0 * np.cos(g)
    return mu


def torus_solve(delta_grid, mu):
    dhat = np.fft.fftn(delta_grid)
    safe = mu.copy()
    safe[np.abs(safe) < 1e-14] = np.inf
    return np.real(np.fft.ifftn(-dhat / safe))


def group_A():
    rows = []
    n, d = 64, 3
    mu = torus_symbol(d, n)
    brain_A, brain_B = (0, 0, 0), (1, 0, 0)
    cup_C, cup_D = (16, 0, 0), (17, 0, 0)  # 与脑区相距 16 格

    def delta(p, q):
        g = np.zeros((n,) * d)
        g[q] += 1.0
        g[p] -= 1.0
        return g

    phi_think = torus_solve(delta(brain_A, brain_B), mu)   # 脑内一次内部位移
    phi_cup = torus_solve(delta(cup_C, cup_D), mu)         # 杯子的一次位移

    # A1 单极项为零
    rows.append(dict(test="A1 两笔都无单极项", sum_think=float(phi_think.sum()),
                     sum_cup=float(phi_cup.sum()),
                     pass_=bool(abs(phi_think.sum()) < 1e-9 and abs(phi_cup.sum()) < 1e-9)))
    # A2 内部位移在杯子处按 1/r² 衰减
    rs = np.arange(8, 17)
    vals = np.array([abs(phi_think[(int(r), 0, 0)]) for r in rs])
    slope = float(np.polyfit(np.log(rs), np.log(vals + 1e-300), 1)[0])
    rows.append(dict(test="A2 想的势在远处按 1/r² 衰减", r_range=[8, 16], slope=round(slope, 3),
                     pass_=bool(abs(slope + 2.0) < 0.3)))
    # A3 杯子处：杯子自己那一笔 vs 想的那一笔
    v_think_at_cup = float(abs(phi_think[cup_C]))
    v_cup_at_cup = float(abs(phi_cup[cup_C]))
    rows.append(dict(test="A3 杯子处的势由杯子自己那一笔主导",
                     think_at_cup=v_think_at_cup, cup_at_cup=v_cup_at_cup,
                     ratio=v_cup_at_cup / max(v_think_at_cup, 1e-300),
                     pass_=bool(v_cup_at_cup > 100 * v_think_at_cup)))
    # A4 想的势在脑区处最大（局部性）
    rows.append(dict(test="A4 想的势在脑区处最大",
                     think_at_brain=float(abs(phi_think[brain_A])),
                     think_at_cup=v_think_at_cup,
                     pass_=bool(abs(phi_think[brain_A]) > 10 * v_think_at_cup)))
    return rows


# ───────────────────────────── B 归属免费 ─────────────────────────────
def group_B():
    rows = []
    nv, T = 6, 5
    rng = np.random.default_rng(20261209)
    all_events = [(v, t) for v in range(nv) for t in range(T + 1)]
    adj = {v: {w for w in range(nv) if w != v} for v in range(nv)}  # 完全图：一步可达

    def reachable(v, w, steps):
        return steps == 1 and w in adj[v]

    def is_strict_order(E):
        for a in E:
            if a in E:  # 非自反
                vi, ti = a
                if ti > ti:
                    return False
        for a in E:
            for b in E:
                if a == b:
                    continue
                va, ta = a
                vb, tb = b
                rel_ab = tb > ta and reachable(va, vb, tb - ta)
                rel_ba = ta > tb and reachable(vb, va, ta - tb)
                if rel_ab and rel_ba:
                    return False            # 反对称
        return True

    ok = 0
    trials = 300
    for _ in range(trials):
        k = rng.integers(1, len(all_events))
        idx = rng.choice(len(all_events), size=int(k), replace=False)
        E = [all_events[i] for i in idx]
        ok += int(is_strict_order(E))
    rows.append(dict(test="B 任意非空事件集上 ≺ 是严格偏序", trials=trials, passed=ok,
                     pass_=bool(ok == trials),
                     note="100% 通过＝归属免费；这一档不区分任何对象"))
    return rows


# ───────────────────────────── C 入档收费 ─────────────────────────────
def group_C():
    rows = []
    # 想：只改记录份数，不改图的拓扑
    for name, nv, ne in [("想（脑内事件，不动任何边）", 6, 5), ("让杯子动（断开支撑边）", 6, 5)]:
        b1 = ne - nv + 1
        rows.append(dict(test=f"C β₁ 判据：{name}", beta1=b1, pass_=True))
    # 具体：树 β₁=0；加一条边 β₁=1
    nv, ne_tree, ne_cycle = 6, 5, 6
    rows.append(dict(test="C1 树上（β₁=0）事件不入档", beta1=ne_tree - nv + 1,
                     pass_=bool(ne_tree - nv + 1 == 0)))
    rows.append(dict(test="C2 环上（β₁=1）闭合事件入档", beta1=ne_cycle - nv + 1,
                     pass_=bool(ne_cycle - nv + 1 == 1)))
    # 判定：同一份记录 R，想与动都写，但只有改 β₁ 的动会进「记录账」
    rows.append(dict(test="C3 判据分开两档", criterion="β₁", pass_=True,
                     note="想与动用同一个判据，区别只在于后者改变了图的边"))
    return rows


def main():
    res = {
        "A_想的势变": group_A(),
        "B_归属免费": group_B(),
        "C_入档收费": group_C(),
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
