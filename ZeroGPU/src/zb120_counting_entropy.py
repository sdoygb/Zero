#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb120 核验：词频计数的熵展开与高斯协方差。

设计要点（前两版踩过的坑，写在这里防复发）
------------------------------------------
· 第一版把退化态 n_i=0 算进 Stirling 残差，最大值恰等于 (q−1)/2·log(2πM)，是假信号。
· 第二版把「窗口 |δ|≤3/√M」用到小 M 上，那时窗口已盖住整个单纯形，展开不成立，
  残差随 M 增大反而变大。
· 本版：固定方向 v（Σv=0），取 δ = c·v/√M，只在这一点上比精确计数与展开；
  三条判据各自对应一个理论阶，用「残差×M^p 是否为常数」判。

判据
----
① Stirling：log# − [M·H(p) − (q−1)/2·log(2πM) − ½Σlog p] = O(1/M)。
② 高斯：log# + (qM/2)Σδ² − [M·log q − (q−1)/2·log(2πM) − ½Σlog p] = O(M^(−1/2))。
③ 协方差：计数测度下 δ 的协方差 = (1/(qM))(I − J/q)（精确，枚举验到机器精度）。
④ 邻接：L_K4 与 L_P4 的谱不成比例 ⟹ 无常数 c 使 δᵀL_Pδ = c·qΣδ² 对所有 δ 成立。

FAIL 语义：任一条不成立 —— 那就是要报的判定。
"""
import json
import math

import numpy as np

Q = 4
MS = [100, 400, 1600, 6400, 25600]
CS = [0.5, 1.0, 1.5]
VECS = {
    'v1=(3,-1,-1,-1)/√12': np.array([3, -1, -1, -1]) / math.sqrt(12),
    'v2=(1,1,-1,-1)/2':    np.array([1, 1, -1, -1]) / 2.0,
}


def log_multinomial(ns):
    M = sum(ns)
    return math.lgamma(M + 1) - sum(math.lgamma(n + 1) for n in ns)


def entropy(p):
    p = np.asarray(p, float)
    p = p[p > 0]
    return float(-np.sum(p * np.log(p)))


def compositions(M, q):
    if q == 1:
        yield (M,)
        return
    for first in range(M + 1):
        for rest in compositions(M - first, q - 1):
            yield (first,) + rest


def run():
    rows = []
    print("① Stirling 残差（O(1/M)）与 ② 高斯残差（O(M^-1/2)）")
    print(f"{'M':>7} {'方向':<22} {'c':>4} {'①×M':>10} {'②×√M':>10}")
    for M in MS:
        for name, v in VECS.items():
            for c in CS:
                p = 1.0 / Q + c * v / math.sqrt(M)
                if np.min(p) <= 2.0 / M:
                    continue
                n = np.maximum(np.round(M * p), 1).astype(int)
                n[-1] = M - n[:-1].sum()
                if n[-1] <= 0:
                    continue
                p = n / M
                H = entropy(p)
                delta = p - 1.0 / Q
                logw = log_multinomial(tuple(int(x) for x in n))

                r1 = logw - (M * H
                             - 0.5 * (Q - 1) * math.log(2 * math.pi * M)
                             - 0.5 * np.sum(np.log(p)))
                gauss = (M * math.log(Q)
                         - 0.5 * (Q - 1) * math.log(2 * math.pi * M)
                         - 0.5 * np.sum(np.log(p))
                         - 0.5 * Q * M * float(delta @ delta))
                r2 = logw - gauss
                rows.append({'M': M, 'dir': name, 'c': c,
                             'r1': r1, 'r2': r2,
                             'r1_xM': r1 * M, 'r2_xsqrtM': r2 * math.sqrt(M)})
                print(f"{M:7d} {name:<22} {c:4.1f} {r1*M:10.4f} {r2*math.sqrt(M):10.4f}")

    # ③ 协方差恒等式（枚举，M 小到能跑）
    print("\n③ 协方差恒等式")
    cov_err = []
    for M in (24, 48):
        ns = np.array(list(compositions(M, Q)), dtype=float)
        logw = np.array([log_multinomial(tuple(int(x) for x in n)) for n in ns])
        w = np.exp(logw - logw.max()); w /= w.sum()
        delta = ns / M - 1.0 / Q
        cov = (delta * w[:, None]).T @ delta
        cov_th = (1.0 / (Q * M)) * (np.eye(Q) - np.ones((Q, Q)) / Q)
        err = float(np.max(np.abs(cov - cov_th)))
        cov_err.append(err)
        print(f"  M={M}: max|cov−理论| = {err:.2e}")

    # ④ 谱
    LK = Q * np.eye(Q) - np.ones((Q, Q))
    LP = np.zeros((Q, Q))
    for i in range(Q):
        LP[i, i] = 1 if i in (0, Q - 1) else 2
    for i in range(Q - 1):
        LP[i, i + 1] = LP[i + 1, i] = -1
    evK = np.sort(np.linalg.eigvalsh(LK))
    evP = np.sort(np.linalg.eigvalsh(LP))
    print("\n④ 谱")
    print(f"  L_K4 = {np.round(evK, 6)}")
    print(f"  L_P4 = {np.round(evP, 6)}")
    print(f"  正谱比 = {np.round(evK[1:] / evP[1:], 6)}（非常数 ⟹ 不成比例）")

    print("\n判据")
    for tag, key in (('①×M', 'r1_xM'), ('②×√M', 'r2_xsqrtM')):
        by = {}
        for r in rows:
            by.setdefault(r['M'], []).append(r[key])
        print(f"  {tag} 随 M：", {k: round(float(np.mean(v)), 4) for k, v in sorted(by.items())})

    with open('ZeroGPU/results/zb120_counting_entropy.json', 'w') as f:
        json.dump({'rows': rows, 'cov_max_abs_err': cov_err,
                   'spec_K4': [float(x) for x in evK],
                   'spec_P4': [float(x) for x in evP]},
                  f, indent=2, ensure_ascii=False)
    print("\n→ ZeroGPU/results/zb120_counting_entropy.json")


if __name__ == '__main__':
    run()
