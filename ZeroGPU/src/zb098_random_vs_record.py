#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
zb098_random_vs_record.py --- 随机突变 vs 记录驱动：两种跨代算子在同一空间上的对比

模型（对应 Zb043 的 (f, g)）：
  X = 长度 L 的二进制串（基因型空间），|X| = 2^L
  f = 粗粒化读出：把 x 的二进制值按箱宽分到 B 个箱（表型），Y = {0..B-1}
  g = 截面：从箱内选一个代表元
      g_R   记录驱动：选箱内适应度最高者（模拟「看着记录选」）
      g_rand 随机：箱内均匀随机选（模拟「闭眼选」）
  适应度 F(x) = 一个峰在 x* 附近的多峰函数（与表型箱无关，避免循环论证）

三个实验：
  E1  像集容量：两种 g 下 |(g∘f)(X)| 的上界（Zb043 定理 2.2）
  E2  种群进化：变异（随机翻转一位）+ 选择（g_R vs g_rand），100 代平均适应度
  E3  新层：把 B 从 16 增到 32，像集上限跳变（Zb043「循环之外」）

用法：python3 ZeroGPU/src/zb098_random_vs_record.py
输出：ZeroGPU/results/zb098_random_vs_record.json
"""
from __future__ import annotations

import json
import os
import random

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print("  [%s] %s%s" % ("v" if cond else "x", name, ("   " + detail) if detail else ""))
    return bool(cond)


def head(t):
    print("\n" + "=" * 90 + "\n" + t + "\n" + "=" * 90)


L = 8
N = 1 << L                      # 256
XS = list(range(N))


def bits(x, L=L):
    return np.array([(x >> k) & 1 for k in range(L)], dtype=float)


# 适应度：峰在 x*=0b10101010 附近（两个峰，避免单峰平凡）
X_STAR = 0b10101010
X_STAR2 = 0b01010101
def fitness(x):
    d1 = np.sum(bits(x) != bits(X_STAR))
    d2 = np.sum(bits(x) != bits(X_STAR2))
    return np.exp(-0.9 * d1) + 0.6 * np.exp(-0.9 * d2)


FIT = np.array([fitness(x) for x in XS])


def bin_of(x, B):
    return min(x * B // N, B - 1)


def g_record(xs):
    """箱内适应度最高者（记录驱动）。"""
    return max(xs, key=lambda x: FIT[x])


def g_random(xs, rng):
    """箱内均匀随机选（随机重播种）。"""
    return xs[rng.integers(0, len(xs))]


head("E1  像集容量：两种 g 都封顶在 |Y| = B（Zb043 定理 2.2）")

B = 16
bins = {b: [x for x in XS if bin_of(x, B) == b] for b in range(B)}
rng = np.random.default_rng(20261111)

img_R = set()
img_rand = set()
for b, xs in bins.items():
    img_R.add(g_record(xs))
    img_rand.add(g_random(xs, rng))

print(f"  B = {B}，|X| = {N}，|Y| = {B}")
print(f"  |(g_R∘f)(X)| = {len(img_R)}；|(g_rand∘f)(X)| = {len(img_rand)}")
check("E1.1 g_R 的像集 ≤ B", len(img_R) <= B)
check("E1.2 g_rand 的像集 ≤ B", len(img_rand) <= B)
check("E1.3 两像集大小相同（容量由 |Y| 定，不由 g 定）", len(img_R) == len(img_rand),
      "记录驱动不增加可分辨状态数")

# 迭代到周期：看像集是否收缩
def orbit_size(g, rng, n_iter=30):
    cur = set(XS)
    sizes = []
    for _ in range(n_iter):
        nxt = set()
        for x in cur:
            b = bin_of(x, B)
            nxt.add(g(bins[b]) if g is g_record else g(bins[b], rng))
        cur = nxt
        sizes.append(len(cur))
    return sizes


orb_R = orbit_size(g_record, rng)
orb_rand = orbit_size(g_random, rng)
print(f"  迭代像集（g_R）: {orb_R[:5]} ... {orb_R[-1]}")
print(f"  迭代像集（g_rand）: {orb_rand[:5]} ... {orb_rand[-1]}")
check("E1.4 迭代像集单调不增（Zb043 推论 2.4）",
      all(orb_R[i + 1] <= orb_R[i] for i in range(len(orb_R) - 1)) and
      all(orb_rand[i + 1] <= orb_rand[i] for i in range(len(orb_rand) - 1)))

head("E2  种群进化：变异（随机翻转一位）+ 选择（g_R vs g_rand），100 代")

POP = 100
GENS = 100
MU = 0.3          # 每代每个个体翻转的概率
rng2 = np.random.default_rng(7)


def mutate(x, rng):
    if rng.random() < MU:
        k = rng.integers(0, L)
        return x ^ (1 << k)
    return x


def evolve(use_record, rng):
    pop = list(rng.integers(0, N, size=POP))
    traj = []
    for _ in range(GENS):
        # 变异
        pop = [mutate(x, rng) for x in pop]
        # 选择：按表型箱分组，每组用 g 选代表，再按组规模补回（简化：全群按箱选）
        by_bin = {}
        for x in pop:
            by_bin.setdefault(bin_of(x, B), []).append(x)
        newpop = []
        for b, xs in by_bin.items():
            rep = g_record(xs) if use_record else g_random(xs, rng)
            newpop.extend([rep] * len(xs))
        pop = newpop
        traj.append(float(np.mean([FIT[x] for x in pop])))
    return traj


traj_R = evolve(True, rng2)
rng3 = np.random.default_rng(7)
traj_rand = evolve(False, rng3)

print(f"  g_R    平均适应度：t=0 {traj_R[0]:.4f} → t=99 {traj_R[-1]:.4f}")
print(f"  g_rand 平均适应度：t=0 {traj_rand[0]:.4f} → t=99 {traj_rand[-1]:.4f}")
check("E2.1 g_R 的平均适应度上升（选择有方向）", traj_R[-1] > traj_R[0] + 0.05,
      f"+{traj_R[-1]-traj_R[0]:.4f}")
check("E2.2 g_rand 的平均适应度不上升（随机选择无方向）", abs(traj_rand[-1] - traj_rand[0]) < 0.05,
      f"{traj_rand[-1]-traj_rand[0]:+.4f}")

head("E3  新层：B 16 → 32，像集上限跳变（Zb043「循环之外」）")

sizes = {}
for B2 in (16, 32):
    bins2 = {b: [x for x in XS if bin_of(x, B2) == b] for b in range(B2)}
    img = {g_record(xs) for xs in bins2.values()}
    sizes[B2] = len(img)
    print(f"  B = {B2}: |Y| = {B2}，|(g_R∘f)(X)| = {len(img)}")
check("E3.1 像集随新层上限增长", sizes[32] > sizes[16],
      f"16→{sizes[16]}，32→{sizes[32]}；容量封顶由 |Y| 给，不由迭代给")

print("\n" + "=" * 90)
print("断言：通过 %d / 不符 %d %s" % (len(PASS), len(FAIL), FAIL if FAIL else ""))
print("=" * 90)

out = {
    "pass": len(PASS),
    "fail": FAIL,
    "config": {"L": L, "|X|": N, "B": B, "POP": POP, "GENS": GENS, "MU": MU},
    "E1": {"img_R": len(img_R), "img_rand": len(img_rand), "B": B,
           "orbit_R": orb_R, "orbit_rand": orb_rand},
    "E2": {"traj_R": traj_R, "traj_rand": traj_rand},
    "E3": {"sizes": sizes},
}
os.makedirs(RES, exist_ok=True)
with open(os.path.join(RES, "zb098_random_vs_record.json"), "w") as fh:
    json.dump(out, fh, ensure_ascii=False, indent=1)
print("-> ZeroGPU/results/zb098_random_vs_record.json")
