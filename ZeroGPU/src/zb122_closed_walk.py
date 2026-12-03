#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb122 核验：闭合词的局部时间二阶矩 —— 闭合约束是重言还是改变形状？

口径先说清
----------
Zb001 的闭合约束 d_w ≡ 0，作用在**单个游走词**上，等价于 X_M = X_0（回到起点）。
所以"闭合词的计数测度"就是 Markov 桥测度。本脚本直接枚举（DP 精确计数，不仿真）
比较三种测度下局部时间 p = n/M 的矩：

  A. 开词，起点均匀（平稳）      —— Zb121 定理 2.3 的对象
  B. 开词，起点固定为 a
  C. 闭词，起点固定为 a 且回到 a —— 桥测度

判据（Zb121 之后定的）
--------------------
① 若 M·(Cov_C − Cov_A) → 0：闭合是**下阶修正**，在二阶矩上不可见 ⟹ 重言。
② 若 → 常数倍：只是标度 ⟹ 重言。
③ 若 → 秩一（或低秩）非零：改变形状 ⟹ 新基候选，但仍要查工具是否标准。

同时查均值：M·(E_C[p] − π) 是否收敛到常数（桥的一阶位移）。

FAIL 语义：判据任一条与预期相反 —— 那就是要报的判定。
"""
import json
import math

import numpy as np

OUT = []


def build(edges, n):
    A = np.zeros((n, n), dtype=int)
    for i, j in edges:
        A[i, j] = A[j, i] = 1
    return A


GRAPHS = {
    'K4': build([(i, j) for i in range(4) for j in range(i + 1, 4)], 4),
    'C4': build([(0, 1), (1, 2), (2, 3), (3, 0)], 4),
    'C6': build([(i, (i + 1) % 6) for i in range(6)], 6),
    'P4': build([(0, 1), (1, 2), (2, 3)], 4),
}


def walk_dist(A, start, M, closed):
    """DP 精确计数：返回 {counts_tuple: 路径数}，counts 覆盖 t=0..M-1。"""
    q = A.shape[0]
    c0 = [0] * q
    c0[start] = 1
    dp = {(start, tuple(c0)): 1}
    for t in range(M):
        ndp = {}
        for (pos, cnt), w in dp.items():
            for nxt in range(q):
                if A[pos, nxt]:
                    c = list(cnt)
                    if t < M - 1:
                        c[nxt] += 1
                    key = (nxt, tuple(c))
                    ndp[key] = ndp.get(key, 0) + w
        dp = ndp
    out = {}
    for (pos, cnt), w in dp.items():
        if closed and pos != start:
            continue
        out[cnt] = out.get(cnt, 0) + w
    return out


def moments(dist, M):
    tot = sum(dist.values())
    if tot == 0:
        return None, None, 0
    keys = list(dist.keys())
    P = np.array(keys, dtype=float) / M
    w = np.array([dist[k] for k in keys], dtype=float)
    w /= tot
    mean = w @ P
    d = P - mean
    cov = (d * w[:, None]).T @ d
    return mean, cov, tot


def analyze(name, A, Ms):
    q = A.shape[0]
    deg = A.sum(axis=1)
    pi = deg / deg.sum()
    d = deg[0]
    regular = bool(np.allclose(deg, deg[0]))
    L = np.diag(deg) - A
    Lp = np.linalg.pinv(L)

    for M in Ms:
        # A：起点均匀（用各起点加权平均）
        meanA = np.zeros(q); covA = np.zeros((q, q))
        for a in range(q):
            m, c, tot = moments(walk_dist(A, a, M, False), M)
            meanA += pi[a] * m; covA += pi[a] * c
        # B：起点固定 0
        meanB, covB, totB = moments(walk_dist(A, 0, M, False), M)
        # C：闭词，起点 0 且回到 0
        meanC, covC, totC = moments(walk_dist(A, 0, M, True), M)
        if meanC is None:
            continue

        dCov = M * (covC - covA)          # 若 →0 则闭合不可见
        dMean = M * (meanC - pi)
        ev = np.linalg.eigvalsh(M * covA)
        evC = np.linalg.eigvalsh(M * covC)
        OUT.append({
            'graph': name, 'q': q, 'd': d, 'regular': regular, 'M': M,
            'n_open_a0': int(totB), 'n_closed_a0': int(totC),
            'tr_M_covA': float(np.trace(M * covA)),
            'tr_M_covC': float(np.trace(M * covC)),
            'norm_M_dCov': float(np.linalg.norm(dCov)),
            'dCov_eig': [float(x) for x in np.linalg.eigvalsh(dCov)],
            'norm_M_dMean': float(np.linalg.norm(dMean)),
            'eigA': [float(x) for x in ev],
            'eigC': [float(x) for x in evC],
        })
        print(f"{name:3s} M={M:2d} |开(a0)|={totB:8d} |闭|={totC:8d} "
              f"tr(MΣ_A)={np.trace(M*covA):.4f} tr(MΣ_C)={np.trace(M*covC):.4f} "
              f"‖M·ΔCov‖={np.linalg.norm(dCov):.2e} ‖M·Δmean‖={np.linalg.norm(dMean):.2e}")

    # 汇总判据
    print(f"\n{name}：‖M·ΔCov‖ 随 M —— ", end='')
    rows = [o for o in OUT if o['graph'] == name]
    print([f"{o['norm_M_dCov']:.2e}" for o in rows])
    print(f"{name}：‖M·Δmean‖ 随 M —— ", end='')
    print([f"{o['norm_M_dMean']:.2e}" for o in rows])


def main():
    print("闭合约束在局部时间二阶矩上是否可见\n")
    for name, A in GRAPHS.items():
        Ms = [6, 8, 10, 12, 16] if name != 'C6' else [6, 8, 10, 12]
        analyze(name, A, Ms)

    print("\n判据")
    for name in GRAPHS:
        rows = [o for o in OUT if o['graph'] == name]
        dc = [o['norm_M_dCov'] for o in rows]
        v = [o['norm_M_dMean'] for o in rows]
        print(f"  {name}: ΔCov {dc[0]:.2e}→{dc[-1]:.2e}（{'收缩' if dc[-1] < dc[0] else '增长'}）"
              f"  Δmean {v[0]:.2e}→{v[-1]:.2e}（{'收缩' if v[-1] < v[0] else '增长'}）")

    with open('ZeroGPU/results/zb122_closed_walk.json', 'w') as f:
        json.dump(OUT, f, indent=2, ensure_ascii=False)
    print("\n→ ZeroGPU/results/zb122_closed_walk.json")


if __name__ == '__main__':
    main()
