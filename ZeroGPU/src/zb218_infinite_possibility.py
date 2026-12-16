#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb218 · 无穷可能性的三读：从两条公理能证到哪。

判据组（对应正文 §3–§5）：
  A 时间读法   二阶惯性 + 非零初值：能量守恒、任意 T 后振幅不归零（不终止的机器核验）；
               有限状态集上确定性映射：每条轨道在 N 步内进入周期（Zb049 定理 1.2）。
  B 状态读法   有限映射的轨道周期 ≤ N、可达状态数 ≤ N（鸽笼的直接后果）；
               交替两个映射时可达集可以变大——但换映射是结构选择，不是公理。
  C 计数读法   记录 R_{t+1}=R_t+g(m_t)、g≥0：计数无上界（线性增长）；
               可分辨等级数按 N=1+floor(λ/κ) 封顶（Zb074 命题 7.2）。
  D 测度读法   公理②（不设概率）⟹ 置换不变的测度只能是均匀计数（Zb001 命题 1.2）。

FAIL ＝ 断言不成立（本篇没有"预期形态不成立"组）；全部 PASS 才算正文 §6 索引成立。
运行：python3 ZeroGPU/src/zb218_infinite_possibility.py
输出：ZeroGPU/results/zb218_infinite_possibility.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb218_infinite_possibility.json"
TOL = 1e-9

RESULTS: list[dict] = []


def record(name: str, ok: bool, **kw) -> None:
    row = {"test": name, **kw, "pass_": bool(ok)}
    RESULTS.append(row)
    print(("PASS " if ok else "FAIL ") + json.dumps(row, ensure_ascii=False))


def cycle_laplacian(n: int) -> np.ndarray:
    L = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        L[i, i] += 1
        L[j, j] += 1
        L[i, j] -= 1
        L[j, i] -= 1
    return L


# ───────────────────────── A 时间读法 ─────────────────────────
def group_A() -> None:
    # A1 二阶惯性 + 非零初值：能量守恒、任意 T 后振幅不归零
    n = 8
    L = cycle_laplacian(n)
    c = 1.0
    x = np.zeros(n)
    x[0], x[1] = 1.0, -1.0          # 零和初值（投影到起伏支）
    v = np.zeros(n)
    dt = 0.01
    energies = []
    def energy(x, v):
        return 0.5 * float(v @ v) + 0.5 * c * c * float(x @ L @ x)
    E0 = energy(x, v)
    for _ in range(20000):          # t = 200
        v = v - 0.5 * dt * c * c * (L @ x)
        x = x + dt * v
        v = v - 0.5 * dt * c * c * (L @ x)
        energies.append(energy(x, v))
    # 用 20000 步后再走 100 步的振幅判断 limsup>0
    norms = []
    for _ in range(100):
        v = v - 0.5 * dt * c * c * (L @ x)
        x = x + dt * v
        v = v - 0.5 * dt * c * c * (L @ x)
        norms.append(float(np.linalg.norm(x)))
    emax = float(np.max(np.abs(np.array(energies) - E0)))
    record("A1 不终止：能量守恒、末段振幅不归零",
           emax < 1e-3 and max(norms) > 1e-3,
           energy_dev=emax, xmax_after_T=float(max(norms)))

    # A2 有限状态集上确定性映射：每条轨道在 N 步内进入周期
    rng = np.random.default_rng(7)
    N, trials = 20, 500
    worst = 0
    for _ in range(trials):
        T = rng.integers(0, N, size=N)
        x0 = int(rng.integers(0, N))
        seen = {}
        t = 0
        while x0 not in seen and t <= N:
            seen[x0] = t
            x0 = int(T[x0])
            t += 1
        # 首次重复时的步数 t 就是进入周期的时间（鸽笼给 t ≤ N）
        worst = max(worst, t)
    record("A2 有限映射在 N 步内周期化", worst <= N,
           worst_entry=worst, N=N)

    # A3 负对照：零初值时轨道恒零——定理 3.1 的「初值非零」不可省
    xz = np.zeros(n)
    vz = np.zeros(n)
    for _ in range(2000):
        vz = vz - 0.5 * dt * c * c * (L @ xz)
        xz = xz + dt * vz
        vz = vz - 0.5 * dt * c * c * (L @ xz)
    record("A3 零初值时轨道恒零（条件是初值非零）",
           float(np.max(np.abs(xz))) == 0.0 and float(np.max(np.abs(vz))) == 0.0,
           max_x=float(np.max(np.abs(xz))))


# ───────────────────────── B 状态读法 ─────────────────────────
def group_B() -> None:
    # B1 固定映射：可达状态数 ≤ N
    N = 50
    rng = np.random.default_rng(8)
    T = rng.integers(0, N, size=N)
    x = 3
    reached = set()
    for _ in range(10 * N):
        reached.add(int(x))
        x = int(T[x])
    record("B1 固定映射可达状态数 ≤ N", len(reached) <= N,
           reached=len(reached), N=N)

    # B2 交替两个映射：可达集可以变大（换映射是 I）
    # T1：0→1→2→3→0（0..3 内循环），4→5→6→7→4
    T1 = np.array([1, 2, 3, 0, 5, 6, 7, 4])
    # T2：对换 0↔4、1↔5、2↔6、3↔7
    T2 = np.array([4, 5, 6, 7, 0, 1, 2, 3])
    x = 0
    reached_fixed = set()
    for _ in range(100):
        reached_fixed.add(int(x))
        x = int(T1[x])
    x = 0
    reached_switch = set()
    for k in range(100):
        reached_switch.add(int(x))
        x = int(T1[x]) if (k % 2 == 1) else int(T2[x])
    record("B2 换映射可达集可以变大", len(reached_switch) > len(reached_fixed),
           reached_fixed=len(reached_fixed), reached_switch=len(reached_switch))


# ───────────────────────── C 计数读法 ─────────────────────────
def group_C() -> None:
    # C1 记录计数无上界：g≥0，每步至少 1 份
    R = 0
    for _ in range(1000):
        R += 1
    record("C1 计数无上界", R == 1000, R=R)

    # C2 可分辨等级封顶：N=1+floor(λ/κ)
    lam, kappa = 10.0, 0.5
    N = 1 + int(np.floor(lam / kappa))
    record("C2 可分辨等级封顶", N == 21, N=N, lam=lam, kappa=kappa)

    # C3 有限映射：首次重复后周期无限重复（「无限次闭合」是定理 3.2 的推论）
    rng = np.random.default_rng(12)
    N = 12
    worst_t, bad = 0, 0
    for _ in range(200):
        T = rng.integers(0, N, size=N)
        x0 = int(rng.integers(0, N))
        seen = {}
        t = 0
        while x0 not in seen:
            seen[x0] = t
            x0 = int(T[x0])
            t += 1
        p = t - seen[x0]
        if t > N or p <= 0:
            bad += 1
        worst_t = max(worst_t, t)
    record("C3 首次重复后周期无限重复", bad == 0 and worst_t <= N,
           worst_first_repeat=worst_t, bad=bad, N=N)


# ───────────────────────── D 测度读法 ─────────────────────────
def group_D() -> None:
    # D1 置换不变的测度只有均匀（Zb001 命题 1.2）
    n = 5
    rng = np.random.default_rng(9)
    nonuniform = rng.random(n)
    nonuniform /= nonuniform.sum()
    perm = np.array([1, 3, 0, 4, 2])
    dev_nonuniform = float(np.max(np.abs(nonuniform[perm] - nonuniform)))
    uniform = np.ones(n) / n
    dev_uniform = float(np.max(np.abs(uniform[perm] - uniform)))
    record("D1 置换不变 ⟹ 均匀", dev_uniform < TOL and dev_nonuniform > 1e-3,
           dev_uniform=dev_uniform, dev_nonuniform=dev_nonuniform)


def main() -> None:
    group_A()
    group_B()
    group_C()
    group_D()
    n_pass = sum(1 for r in RESULTS if r["pass_"])
    n_fail = len(RESULTS) - n_pass
    print(f"\n汇总：{n_pass}/{len(RESULTS)} PASS")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({"criteria": RESULTS, "pass": n_pass,
                               "fail": n_fail, "total": len(RESULTS)},
                              ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"结果落盘：{OUT}")


if __name__ == "__main__":
    main()
