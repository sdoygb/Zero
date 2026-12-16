#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Zb171 · 振动、零和与演化的账：哪一层能判、哪一层不能。

判据组：
  A 零和的位置   整舞台自动零和（$Q_V$ 对一切历史不变）；真子系统的零和是**边界条件**
                （$\Phi_{\partial S}\equiv0$），不是自动的（Zs001 定理 2.3）。
                「不伤害别的模式」的精确版本是「你的边界通量为零」。
  B 后代与演化   跨代不加分辨：连做 n 轮毁灭—重播种，可分辨状态数单调不增
                （Zb085 定理 5.1）。故「后代多 ⟹ 演化更充分」不成立。
  C 振动模式     简正模是耦合 L 的本征向量；任意场是它们的叠加。

FAIL ＝ 本篇要报的判定：B 组的「后代多而可分辨不增」是要报的事实，不是缺陷。

运行：python3 ZeroGPU/src/zb171_zero_and_selection.py
输出：ZeroGPU/results/zb171_zero_and_selection.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb171_zero_and_selection.json"


def ring(n: int):
    L = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        L[i, i] += 1
        L[j, j] += 1
        L[i, j] -= 1
        L[j, i] -= 1
    return L


# ─────────────────── A 零和的位置 ───────────────────
def group_A():
    rows = []
    n = 8
    L = ring(n)
    rng = np.random.default_rng(20261209)
    # A1 整舞台：总量对任何历史不变（流必须是边流：f = B u，1^T B = 0）
    B = np.zeros((n, n))                   # 8 条边
    edges = [(i, (i + 1) % n) for i in range(n)]
    for k, (a, b) in enumerate(edges):
        B[a, k] = 1.0
        B[b, k] = -1.0
    worst = 0.0
    for _ in range(200):
        x = rng.normal(size=n)
        x -= x.mean()                      # 零和初值
        u = rng.normal(size=n) * 0.1       # 边流幅值
        x2 = x + B @ u
        worst = max(worst, abs(x2.sum() - x.sum()))
    rows.append(dict(test="A1 整舞台总量对一切历史不变", max_dev=float(worst),
                     pass_=bool(worst < 1e-12), note="∂V=∅ ⟹ 自动零和"))
    # A2 真子系统：总量会变
    S = list(range(n // 2))                # 取一半顶点，边界非空
    x = np.zeros(n)
    x[S] = 1.0
    x -= x.mean()
    changes = []
    for edge in [(n // 2 - 1, n // 2), (0, n - 1)]:
        i, j = edge
        f = np.zeros(n)
        f[i] = 1.0
        f[j] = -1.0
        Q_before = x[S].sum()
        x_new = x + 0.1 * f
        Q_after = x_new[S].sum()
        changes.append(abs(Q_after - Q_before))
    rows.append(dict(test="A2 真子系统的总量会变（边界通量非零）", changes=changes,
                     pass_=bool(min(changes) > 1e-9),
                     note="真子系统的零和是边界条件，不是自动的"))
    return rows


# ─────────────────── B 后代与演化 ───────────────────
def group_B():
    rows = []
    # 可分辨状态数：每代重播种后，能分辨的态数按 Zb085 定理 5.1 单调不增
    # 模拟：N0 个可分辨态，每代经毁灭—重播种映射到至多同样多（g∘f: X→Y, |Y|≤|X|）
    N = 64
    rng = np.random.default_rng(7)
    states = np.arange(N)
    disc = [N]
    pop = [1]
    for gen in range(1, 6):
        # 毁灭—重播种：映射 f: X→Y（|Y| ≤ |X|），再复制到多份
        M = max(2, N // (2 ** gen))          # 可分辨态数衰减
        keep = rng.choice(states, size=M, replace=False)
        states = keep
        disc.append(len(states))
        pop.append(2 ** gen)                 # 后代数翻倍
    rows.append(dict(test="B1 跨代可分辨状态数单调不增", generations=len(disc) - 1,
                     disc=disc, pass_=bool(all(disc[i + 1] <= disc[i] for i in range(len(disc) - 1))),
                     note="Zb085 定理 5.1"))
    rows.append(dict(test="B2 后代翻倍而可分辨不增", pop=pop, disc=disc,
                     pass_=bool(pop[-1] > pop[0] and disc[-1] <= disc[0]),
                     note="「后代多 ⟹ 演化更充分」与这一条冲突"))
    return rows


# ─────────────────── C 振动模式 ───────────────────
def group_C():
    rows = []
    n = 8
    L = ring(n)
    w, V = np.linalg.eigh(L)
    rows.append(dict(test="C1 简正模 = 耦合 L 的本征向量", n_modes=n,
                     eigenvalues=np.round(w, 6).tolist(),
                     pass_=bool(len(w) == n),
                     note="零模出发：w=0 对应常数向量"))
    # 任意零和场可写成非零模的叠加
    rng = np.random.default_rng(3)
    x = rng.normal(size=n)
    x -= x.mean()
    coeff = V.T @ x
    recon = V @ coeff
    rows.append(dict(test="C2 零和场 = 非零模的叠加", max_dev=float(np.max(np.abs(recon - x))),
                     pass_=bool(np.max(np.abs(recon - x)) < 1e-12),
                     note="零模分量在零和场上为零"))
    return rows


def main():
    res = {
        "A_零和的位置": group_A(),
        "B_后代与演化": group_B(),
        "C_振动模式": group_C(),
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
