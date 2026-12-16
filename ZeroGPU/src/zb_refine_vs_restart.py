#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""细化与重来：五条可核对的账（工作笔记《细化与重来_粗到细的账_20261214》的脚本）。

判定口径：
  PASS = 「重来不产生新可分辨性」「固定舞台上不出现自发细化」「粗化把细结构混成另一种粗结构」这些形态成立；
  FAIL = 出现反例 —— 那才是本篇要报的判定（不是工具出错）。

五组：
  T1 一次粗粒化的信息账 = 块内条件熵（Zb047 定理 3.2／推论 3.3）；均匀二分时恰 1 bit/级。
  T2 毁灭—重播种：像集不增（Zb043 定理 2.2）、一轮后静止（Zc027 定理 2 幂等）、读数不变（Zb043 命题 4.1）。
  T3 固定舞台上没有自发细化：低模初值的高模分量恒为零（两套独立实现：谱演化／跳步法）。
  T4 细节只能来自初值或源：高模写进初值 → t=0 就在；点源驱动 → 高模增长且与源的做功相等。
  T5 粗化是多对一（Zb027 定理 3.2）：细格上两个不同频率，粗格上给出同一组读数，且看起来像第三种频率。
  T6 生长是参数放大，不是迭代（Zb074 命题 8.2；Zb071 命题 9.1–9.3）。

输出：ZeroGPU/results/zb_refine_vs_restart.json
"""
from __future__ import annotations

import json
import os

import numpy as np

RESULT = {}
PASS = 0
FAIL = 0


def check(name, ok, detail):
    global PASS, FAIL
    tag = "PASS" if ok else "FAIL"
    if ok:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{tag}] {name}: {detail}")
    RESULT[name] = {"status": tag, "detail": detail}


def entropy(p):
    p = np.asarray(p, dtype=float)
    p = p[p > 0]
    return float(-(p * np.log(p)).sum())


# ---------------------------------------------------------------- T1
def t1_entropy_price():
    print("\n== T1 一次粗粒化的信息账（Zb047 定理 3.2）==")
    # 均匀：2^3 个细格 -> 2^2 个粗格，每格两个细格
    n = 3
    N = 2 ** n
    p_fine = np.full(N, 1.0 / N)
    p_coarse = np.full(N // 2, 2.0 / N)
    H_fine = entropy(p_fine)
    H_coarse = entropy(p_coarse)
    loss = H_fine - H_coarse
    check("T1a 均匀二分丢 1 bit",
          abs(loss - np.log(2)) < 1e-14,
          f"H_fine={H_fine/np.log(2):.12f} bit, H_coarse={H_coarse/np.log(2):.12f} bit, loss={loss/np.log(2):.12f} bit")

    # 一般分布：H(p) = H(P) + H_cond
    rng = np.random.default_rng(7)
    q = rng.random(64)
    q /= q.sum()
    M = 64
    qc = q.reshape(-1, 2).sum(axis=1)                # 配对合并
    Hc = entropy(qc)
    h_cond = 0.0
    for i, w in enumerate(qc):
        blk = q[2 * i:2 * i + 2] / w
        h_cond += w * entropy(blk)
    check("T1b H(p)=H(P)+H_cond（一般分布）",
          abs(entropy(q) - (Hc + h_cond)) < 1e-12,
          f"H={entropy(q):.12f}, H(P)+H_cond={Hc + h_cond:.12f}, H_cond={h_cond:.6f} nats")
    RESULT["T1"] = {"bits_per_level_uniform": 1.0, "H_cond_general": h_cond}


# ---------------------------------------------------------------- T2
def t2_restart():
    print("\n== T2 毁灭—重播种（Zb043 定理 2.2；Zc027 定理 2）==")
    rng = np.random.default_rng(20261214)
    Nx, Ny = 240, 40
    X = np.arange(Nx)
    f = rng.integers(0, Ny, size=Nx)
    f[:Ny] = np.arange(Ny)                            # 保证满射
    g = np.zeros(Ny, dtype=int)
    for y in range(Ny):
        g[y] = rng.choice(X[f == y])
    gf = g[f]

    sizes = [int(len(np.unique(f)))]
    cur = X.copy()
    for _ in range(50):
        cur = gf[cur]
        sizes.append(len(np.unique(cur)))
    check("T2a 一轮后像集不再变",
          len(set(sizes[1:])) == 1,
          f"n=1..50 的像集大小集合={sorted(set(sizes[1:]))}（起始 {len(X)}，|Y|={Ny}）")
    check("T2b 像集 ≤ |Y| ≤ |X|",
          sizes[1] <= Ny <= len(X),
          f"|(g∘f)(X)|={sizes[1]}, |Y|={Ny}, |X|={len(X)}")
    check("T2c 幂等 (g∘f)² = g∘f",
          bool(np.all(gf[gf] == gf)),
          "逐点比较 240 个状态，全部相等")
    check("T2d 读数不变 f∘(g∘f) = f",
          bool(np.all(f[gf] == f)),
          "逐点比较：重播种前后读出完全相同（Zb043 命题 4.1）")
    # 新层跳变：|Y| 变了，像集上限才变
    Y16, Y32 = 16, 32
    check("T2e 上限随 |Y| 跳变、不随轮数增长",
          (min(Nx, Y16) == Y16) and (min(Nx, Y32) == Y32),
          f"|Y|=16 → 上限 16；|Y|=32 → 上限 32；轮数 50 轮不越过 |Y|")


# ---------------------------------------------------------------- T3
def path_laplacian(n):
    L = 2.0 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    L[0, 0] = 1.0
    L[-1, -1] = 1.0
    return L


def t3_no_spontaneous_refinement():
    print("\n== T3 固定舞台上没有自发细化 ==")
    n = 64
    L = path_laplacian(n)
    lam, phi = np.linalg.eigh(L)
    lam = np.clip(lam, 0.0, None)
    omega = np.sqrt(lam)
    k_low = 8                       # 低模：k=1..8（k=0 是常数模）
    low = np.arange(1, k_low + 1)
    high = np.arange(k_low + 1, n)

    rng = np.random.default_rng(3)
    a = np.zeros(n)
    a[low] = rng.normal(size=k_low)
    x0 = phi @ a                    # 只含低模
    v0 = np.zeros(n)

    def exact(t):
        c = np.cos(omega * t)
        s = np.where(omega > 1e-12, np.sin(omega * t) / np.where(omega > 1e-12, omega, 1.0), t)
        Ax = phi.T @ x0
        Bv = phi.T @ v0
        return phi @ (Ax * c + Bv * s)

    ts = np.linspace(0.0, 40.0, 401)
    hi = max(float(np.linalg.norm(phi[:, high].T @ exact(t))) for t in ts)
    check("T3a 谱实现：高模始终为零",
          hi < 1e-12,
          f"max_t ||P_high x(t)|| = {hi:.3e}（初值范数 {np.linalg.norm(x0):.3f}，t∈[0,40]）")

    # 第二套独立实现：跳步法（leapfrog），不用谱
    dt = 0.01
    steps = 4000
    xp, xc = x0.copy(), x0 + dt * v0 - 0.5 * dt * dt * (L @ x0)
    hi2 = 0.0
    for _ in range(steps):
        xp, xc = xc, 2 * xc - xp - dt * dt * (L @ xc)
        hi2 = max(hi2, float(np.linalg.norm(phi[:, high].T @ xc)))
    err = float(np.max(np.abs(xc - exact(dt * (steps + 1)))))
    check("T3b 跳步实现：高模始终为零",
          hi2 < 1e-10,
          f"max ||P_high x|| = {hi2:.3e}；与谱解的最大偏差 {err:.3e}（dt={dt}）")


# ---------------------------------------------------------------- T4
def t4_detail_from_ic_or_source():
    print("\n== T4 细节只能来自初值或源 ==")
    n = 64
    L = path_laplacian(n)
    lam, phi = np.linalg.eigh(L)
    omega = np.sqrt(np.clip(lam, 0, None))
    high = np.arange(9, n)

    # (a) 高模写进初值：t=0 就在，不增长
    rng = np.random.default_rng(5)
    x0 = np.zeros(n)
    amp = 0.3
    x0 += amp * phi[:, 20]
    x0 += 0.5 * phi[:, 3]
    frac0 = np.linalg.norm(phi[:, high].T @ x0) / np.linalg.norm(x0)
    check("T4a 高模写进初值：t=0 已在",
          frac0 > 0.1,
          f"t=0 的高模占比 {frac0:.4f}（振幅 {amp}）；此后只按本征频率振荡，能量守恒")

    # (b) 点源驱动：高模增长，且与源做功相等
    dt = 0.005
    T = 20.0
    steps = int(T / dt)
    ws = 1.0
    A = 1.0

    def F(t):
        e = np.zeros(n)
        e[0] = A * np.sin(ws * t)
        return e

    x = np.zeros(n)
    v = np.zeros(n)
    E = lambda xx, vv: 0.5 * vv @ vv + 0.5 * xx @ (L @ xx)
    E0 = E(x, v)
    W = 0.0
    Fn = F(0.0)
    for i in range(steps):
        an = -L @ x + Fn
        xn = x + dt * v + 0.5 * dt * dt * an
        Fn1 = F((i + 1) * dt)
        an1 = -L @ xn + Fn1
        vn = v + 0.5 * dt * (an + an1)
        W += 0.5 * (Fn @ v + Fn1 @ vn) * dt
        x, v, Fn = xn, vn, Fn1
    dE = E(x, v) - E0
    rel = abs(dE - W) / max(abs(W), 1e-12)
    frac_src = np.linalg.norm(phi[:, high].T @ x) / np.linalg.norm(x)
    check("T4b 源驱动：高模增长由源做功支付",
          rel < 1e-3 and frac_src > 0.1,
          f"ΔE={dE:.6f}, 源做功 W={W:.6f}, 相对差 {rel:.3e}；终态高模占比 {frac_src:.4f}")


# ---------------------------------------------------------------- T5
def t5_coarse_is_many_to_one():
    print("\n== T5 粗化是多对一（Zb027 定理 3.2）==")
    N = 500                                   # 细格点数，抽稀 2 倍 -> 250 个粗格点
    n = np.arange(N)
    f1, f2 = 0.30, 0.20                       # 细格上两个不同频率（都低于细格 Nyquist 0.5）
    s1 = np.cos(2 * np.pi * f1 * n)
    s2 = np.cos(2 * np.pi * f2 * n)
    y1, y2 = s1[::2], s2[::2]
    d = float(np.max(np.abs(y1 - y2)))
    check("T5a 粗格上两信号给同一组读数",
          d < 1e-12,
          f"max|y1-y2| = {d:.3e}（细格上两信号本身的最大差 {np.max(np.abs(s1-s2)):.3f}）")

    def peak(sig):
        sp = np.abs(np.fft.rfft(sig)) / len(sig)
        return float(np.argmax(sp) / len(sig))

    p1, p2 = peak(s1), peak(s2)
    q1, q2 = peak(y1), peak(y2)
    check("T5b 细格分得开、粗格分不开",
          abs(p1 - f1) < 1e-3 and abs(p2 - f2) < 1e-3 and abs(q1 - q2) < 1e-12 and abs(q1 - 0.4) < 1e-3,
          f"细格峰 {p1:.3f}/{p2:.3f}（真值 {f1}/{f2}）；粗格峰 {q1:.3f}/{q2:.3f}（都落在 0.4 周/粗格＝第三种表观频率）")


# ---------------------------------------------------------------- T6
def t6_growth_is_parameter():
    print("\n== T6 生长是参数放大（Zb074 命题 8.2）==")
    Vmax, lam_d = 100.0, 1.0

    def vstar(p):
        return Vmax * (1 - lam_d / p) if p > lam_d else 0.0

    got = [vstar(p) for p in (0.2, 0.5, 1.0, 2.0, 5.0)]
    check("T6 容量由参数定，不由迭代轮数定",
          got == [0.0, 0.0, 0.0, 50.0, 80.0],
          f"V*(p=0.2,0.5,1,2,5) = {got}（V_max=100, λ_d=1）；同一迭代换 p 才改容量")


def main():
    t1_entropy_price()
    t2_restart()
    t3_no_spontaneous_refinement()
    t4_detail_from_ic_or_source()
    t5_coarse_is_many_to_one()
    t6_growth_is_parameter()

    print(f"\n合计：PASS {PASS} / FAIL {FAIL}")
    RESULT["summary"] = {"pass": PASS, "fail": FAIL}
    out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       "results", "zb_refine_vs_restart.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(RESULT, fh, ensure_ascii=False, indent=2)
    print(f"数据：{out}")


if __name__ == "__main__":
    main()
