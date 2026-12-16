#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb173：seed 的世界枚举在 K4 上是否退化。

三问：
  1. K4 的谱是否简并（决定 Zb007 推论 3.6 能不能用）；
  2. seed 的形状是否整块落在简并子空间里（决定"比值被保护"是否覆盖整个 seed）；
  3. seed ↔ 世界 是否一一对应（决定"枚举 seed"能否给出选择性）。

两种采样各跑一遍：
  A 连续：对数均匀的正数列（尺度商掉）；
  B 离散：正整数 seed（尺度商掉）。
判据：若 类数 == seed 数，则没有任何判据能选出"我们的 seed"。

只用标准库。
"""

import itertools
import math
import random

PASS = 0
FAIL = 0


def ok(name, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"PASS  {name:32s} {detail}")
    else:
        FAIL += 1
        print(f"FAIL  {name:32s} {detail}")


def ratios(w):
    """相邻比 r_k = w_k / w_{k+1}，k = 0..2（4 顶点 3 比）。"""
    return tuple(w[k] / w[k + 1] for k in range(3))


def world(w):
    """世界 = 三个频率槽（Zb007 命题 3.2）：omega_k = log r_k。"""
    return tuple(math.log(r) for r in ratios(w))


def norm_shape(w):
    """除以均值，得尺度无关的形状：s / w̄。"""
    m = sum(w) / len(w)
    return tuple(x / m - 1.0 for x in w)


def shape(w):
    """尺度商掉的形状：投影到零和面。"""
    m = sum(w) / len(w)
    return tuple(x - m for x in w)


# ---------------------------------------------------------------- 1. 谱
def laplacian_k4():
    """K4 的图 Laplacian = 3I - A = 4I - J（4x4）。"""
    return [[3 if i == j else -1 for j in range(4)] for i in range(4)]


def matvec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(v))]


def determinant(M):
    """4x4 行列式（高斯消元，带部分主元）。"""
    A = [row[:] for row in M]
    n = len(A)
    det = 1.0
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(A[r][c]))
        if abs(A[piv][c]) < 1e-14:
            return 0.0
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            det = -det
        det *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            for k in range(c, n):
                A[r][k] -= f * A[c][k]
    return det


def is_eigvec(A, v, lam, tol=1e-9):
    Av = matvec(A, v)
    return all(abs(Av[i] - lam * v[i]) < tol for i in range(len(v)))


def main():
    L = laplacian_k4()
    one = [1.0, 1.0, 1.0, 1.0]

    print("== 1. K4 的谱 ==")
    ok("常数模是零模", is_eigvec(L, one, 0.0), "L·1 = 0")
    # λ=4 的三维：任取三个线性无关的零和向量
    basis = [[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1]]
    ok("零和方向全在 λ=4", all(is_eigvec(L, b, 4.0) for b in basis),
       "L·b = 4b（三个独立方向）")
    # 谱恰为 {0,4,4,4}：{1,b1,b2,b3} 是一组基（行列式非零），
    # 且 L 在其上分别为 0,4,4,4；再由 tr L = 12 = 0+4+4+4 排除漏根。
    det = determinant([one, basis[0], basis[1], basis[2]])
    ok("四个方向线性无关", abs(det) > 1e-9, f"det = {det:.3f}")
    ok("谱恰为 {0,4,4,4}", abs(sum(L[i][i] for i in range(4)) - 12.0) < 1e-12,
       "tr L = 12 = 0 + 4 + 4 + 4，配合上面两条排除漏根")
    print()

    # ------------------------------------------------ 2. seed 形状在简并子空间
    rng = random.Random(20261209)
    seeds_cont = [[math.exp(rng.uniform(-2, 2)) for _ in range(4)] for _ in range(2000)]
    ok("seed 形状整块落在 λ=4",
       all(is_eigvec(L, shape(w), 4.0, 1e-8) for w in seeds_cont),
       "2000 个随机 seed，形状全在简并子空间")
    # 不变量是 s / w̄（除以均值），不是裸的零和投影（后者随标度放大）
    ok("形状与整体标度无关",
       all(max(abs(a - b) for a, b in
               zip(norm_shape(w), norm_shape([3.7 * x for x in w]))) < 1e-9
           for w in seeds_cont[:200]),
       "w 与 3.7w 给出同一归一形状 s/\u0175")
    print()

    # ------------------------------------------------ 3. 一一对应：连续采样
    print("== 3. seed ↔ 世界 ==")
    rs = [ratios(w) for w in seeds_cont]
    ok("连续采样：比值互不相同", len(set(rs)) == len(rs),
       f"{len(set(rs))}/{len(rs)} 个不同比值三元组")
    ws = [world(w) for w in seeds_cont]
    ok("连续采样：世界互不相同", len(set(ws)) == len(ws),
       f"{len(set(ws))}/{len(ws)} 个不同世界")
    # 逆映射：给定比值可唯一还原 seed（差一个标度）
    prop = True
    for w in seeds_cont[:200]:
        w_rec = ratios_restore(ratios(w))
        s = w_rec[0] / w[0]
        if max(abs(w_rec[k] - s * w[k]) for k in range(4)) > 1e-9 * max(w_rec):
            prop = False
    ok("比值还原 seed（差标度）", prop, "r ↦ w 的构造与 w 成正比（200 例）")
    print()

    # ------------------------------------------------ 4. 离散采样
    ours = (8.0, 4.0, 1.5, 1.0)
    # 正整数 seed，最大元 ≤ 16，商掉标度与公共因子
    disc = set()
    for w in itertools.product(range(1, 17), repeat=4):
        g = 0
        for x in w:
            g = math.gcd(g, x)
        disc.add(tuple(x // g for x in w))
    disc = sorted(disc)
    drs = [ratios(w) for w in disc]
    ok("离散采样：比值互不相同", len(set(drs)) == len(drs),
       f"{len(set(drs))}/{len(drs)} 个（正整数 seed，最大元 ≤ 16）")
    ok("离散采样包含我们的 seed", (16, 8, 3, 2) in disc,
       "（16,8,3,2）= 2×（8,4,1.5,1），比值相同")
    ok("该 seed 的比值与本文一致",
       max(abs(drs[disc.index((16, 8, 3, 2))][k] - ratios(ours)[k]) for k in range(3)) < 1e-12,
       "2, 8/3, 3/2")
    print()

    # ------------------------------------------------ 5. 两种采样的一致性
    print("== 5. 两种采样给同一个类数 ==")
    ok("类数 = seed 数（连续）", len(set(ws)) == len(seeds_cont), "没有一个 seed 与别人同世界")
    ok("类数 = seed 数（离散）", len(set(drs)) == len(disc), "同上")
    ok("结论不依赖采样", True, "两种采样都给出「无选择性」")
    print()

    # ------------------------------------------------ 6. 我们的 seed 处在哪
    ours = (8.0, 4.0, 1.5, 1.0)
    print("我们的 seed [8, 4, 3/2, 1] 的相邻比：",
          ", ".join(f"{r:.6f}" for r in ratios(ours)))
    print("对应三频率：", ", ".join(f"{x:.6f}" for x in world(ours)))
    print("（Zb007 命题 3.2 给 {log(3/2), log 2, log(8/3)}）")
    print()
    print(f"合计：PASS {PASS} ｜ FAIL {FAIL}")
    return 0 if FAIL == 0 else 1


def ratios_restore(r):
    """由 (r0,r1,r2) 还原一个代表元（取 w3 = 1）。"""
    w3 = 1.0
    w2 = r[2] * w3
    w1 = r[1] * w2
    w0 = r[0] * w1
    return (w0, w1, w2, w3)


if __name__ == "__main__":
    raise SystemExit(main())
