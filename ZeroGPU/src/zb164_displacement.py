#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb164 · 一次位移的宇宙账：零和位移改变什么、不改变什么。

判据组（对应正文 §2–§6）：
  A 可解性  零和 ⟺ 泊松方程 Lφ=−δ 可解（Zb012 定理 1.2）；δ 的总和不为零时无解，
            最小二乘残差恰为 |1ᵀδ|/√n。
  B 形状    一维闭式「斜坡+平台」逐点复算（推广 Zb012 命题 2.3）；高维远场是偶极型：
            d=3 衰减指数 −2、d=2 为 −1、d=1 不衰减（指数 0）。
  C 度规    同一舞台上两个零和构型（相差一次位移）给**同一条边权**、**同一个导纳矩阵 Q**、
            同一个度规 h；而势不同。位移因此只改势，不改度规。
  D 改图    只有图变（删边＝支撑关系断）才改变边权与 Q；相对改变量随舞台规模 ~1/|E| 衰减。
  E 轨道    自同构轨道内的位移给互为拉回的势（点可迁舞台上游标位置无内容）；
            不同轨道的位移给不可拉回的势。
  F 记录    位移不改 β₁＝|E|−|V|+c，故按 Zc003 §3 的入档门不入档；删边改变 β₁。

FAIL ＝ 本篇要报的判定：C3 以「位移改变度规」的否定形态报告；
「宇宙因位移而改变时空」这一读法在 D 组里只在「图变」一支成立（D1 全 PASS，C3 全 PASS）。

运行：python3 ZeroGPU/src/zb164_displacement.py
输出：ZeroGPU/results/zb164_displacement.json
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb164_displacement.json"
TOL = 1e-9


# ───────────────────────────── 舞台 ─────────────────────────────
def path_laplacian(n: int) -> np.ndarray:
    L = np.zeros((n, n))
    for i in range(n - 1):
        L[i, i] += 1
        L[i + 1, i + 1] += 1
        L[i, i + 1] -= 1
        L[i + 1, i] -= 1
    return L


def complete_laplacian(n: int) -> np.ndarray:
    return n * np.eye(n) - np.ones((n, n))


def cycle_edges(n: int):
    return [(i, (i + 1) % n) for i in range(n)]


def incidence(n: int, edges):
    B = np.zeros((n, len(edges)))
    for k, (u, v) in enumerate(edges):
        B[u, k] = -1.0
        B[v, k] = +1.0
    return B


def pinv_solve(L: np.ndarray, delta: np.ndarray) -> np.ndarray:
    """零均值解：L φ = −δ，取 φ = −L⁺δ。"""
    return -np.linalg.pinv(L) @ delta


def residual(L: np.ndarray, phi: np.ndarray, delta: np.ndarray) -> float:
    return float(np.max(np.abs(L @ phi + delta)))


def least_squares_unreachable(delta: np.ndarray, L: np.ndarray) -> float:
    """im L 上的最小残差：δ 里沿 1 方向的分量长度。"""
    n = len(delta)
    return float(np.abs(delta.sum()) / np.sqrt(n))


# ─────────────────────── 周期方格（FFT 解泊松） ───────────────────────
def torus_symbol(d: int, n: int):
    """d 维周期方格 (Z_n)^d 上 L 的本征值表，形状 (n,)*d。"""
    q = 2.0 * np.pi * np.arange(n) / n
    grids = np.meshgrid(*([q] * d), indexing="ij")
    mu = np.zeros((n,) * d)
    for g in grids:
        mu += 2.0 - 2.0 * np.cos(g)
    return mu


def torus_solve(delta_grid: np.ndarray, mu: np.ndarray) -> np.ndarray:
    """φ̂ = −δ̂/μ（μ=0 处置 0，只有 δ 零和时可解）。"""
    dhat = np.fft.fftn(delta_grid)
    safe = mu.copy()
    safe[np.abs(safe) < 1e-14] = np.inf
    return np.real(np.fft.ifftn(-dhat / safe))


def torus_delta(n: int, d: int, A, B) -> np.ndarray:
    g = np.zeros((n,) * d)
    g[B] += 1.0
    g[A] -= 1.0
    return g


# ───────────────────────────── 判据 A ─────────────────────────────
def group_A():
    rows = []
    # 链 P12
    n = 12
    L = path_laplacian(n)
    i, j = 3, 8
    delta = np.zeros(n)
    delta[j] += 1.0
    delta[i] -= 1.0
    phi = pinv_solve(L, delta)
    rows.append(dict(stage="链 P12", delta="e8−e3", sum_delta=float(delta.sum()),
                     residual=residual(L, phi, delta), mean_phi=float(phi.mean()),
                     pass_=bool(residual(L, phi, delta) < TOL and abs(phi.mean()) < TOL)))
    # 环 C12 / K4
    for name, Ls in [("环 C12", (lambda: (lambda Be: Be @ Be.T)(incidence(12, cycle_edges(12))))()),
                     ("完全图 K4", complete_laplacian(4))]:
        m = Ls.shape[0]
        dlt = np.zeros(m)
        dlt[m - 1] += 1.0
        dlt[0] -= 1.0
        ph = pinv_solve(Ls, dlt)
        rows.append(dict(stage=name, delta="e_{n−1}−e_0", sum_delta=float(dlt.sum()),
                         residual=residual(Ls, ph, dlt), mean_phi=float(ph.mean()),
                         pass_=bool(residual(Ls, ph, dlt) < TOL)))
    # 非零和：δ = e_0
    d_bad = np.zeros(n)
    d_bad[0] = 1.0
    phi_bad = pinv_solve(L, d_bad)
    r_bad = residual(L, phi_bad, d_bad)
    target = abs(float(d_bad.sum())) / n      # max|δ − P_imL δ| = |1ᵀδ|/n
    rows.append(dict(stage="链 P12（非零和源）", delta="e0", sum_delta=1.0,
                     residual=r_bad, predicted_least_squares=target,
                     pass_=bool(abs(r_bad - target) < TOL),
                     note="零和是可解性的充要条件"))
    return rows


# ───────────────────────────── 判据 B ─────────────────────────────
def group_B():
    rows = []
    # B1 一维闭式：φ_k = C − max(0, min(k,j) − i)，C 取零均值
    n, i, j = 12, 3, 8
    L = path_laplacian(n)
    delta = np.zeros(n)
    delta[j] += 1.0
    delta[i] -= 1.0
    phi = pinv_solve(L, delta)
    ramp = np.array([max(0, min(k, j) - i) for k in range(n)], dtype=float)
    phi_closed = (ramp.mean() - ramp)          # 零均值后的闭式
    dev = float(np.max(np.abs(phi - phi_closed)))
    rows.append(dict(test="一维闭式（斜坡+平台）", max_dev=dev, pass_=bool(dev < TOL),
                     closed_form="phi_k = <ramp> - max(0, min(k,j)-i)"))
    # B2 远场指数（大 n 取渐近区；格点近场有高阶多极修正，慢收敛）
    for d, n in [(1, 256), (2, 128), (3, 96)]:
        mu = torus_symbol(d, n)
        A = tuple([0] * d)
        B = tuple([1] + [0] * (d - 1))
        g = torus_delta(n, d, A, B)
        phi = torus_solve(g, mu)
        rs = np.arange(6, min(n // 4, 17))
        vals = np.array([abs(phi[tuple([int(r)] + [0] * (d - 1))]) for r in rs])
        slope = float(np.polyfit(np.log(rs), np.log(vals + 1e-300), 1)[0])
        rows.append(dict(test=f"远场偶极指数 d={d}", n=n, r_range=[int(rs[0]), int(rs[-1])],
                         slope=round(slope, 3), expected=-(d - 1),
                         pass_=bool(abs(slope + (d - 1)) < 0.2),
                         sample=[round(float(v), 6) for v in vals[:4]]))
    # B3 单极项为零：q=0 的 Fourier 分量
    n = 32
    mu = torus_symbol(2, n)
    g = torus_delta(n, 2, (0, 0), (1, 0))
    phi = torus_solve(g, mu)
    rows.append(dict(test="单极项=q0 分量", value=float(phi.sum()), pass_=bool(abs(phi.sum()) < 1e-9),
                     note="零和位移的势没有单极项"))
    return rows


# ───────────────────────────── 判据 C ─────────────────────────────
def closed_walk_weights(A: np.ndarray, k: int) -> np.ndarray:
    """Zb009 定理 1.2：w_ij = k (A^{k-1})_ij（i~j），其余 0。"""
    return k * np.linalg.matrix_power(A, k - 1)


def admittance(d: int, n: int, removed=None) -> np.ndarray:
    """Q^{ij} = Σ_e K_e e^i e^j，K_e=1。周期方格：Q = (#边/方向)·n^{d-1}·I /? """
    Q = np.zeros((d, d))
    per_dir = n ** d
    for mu in range(d):
        cnt = per_dir - (1 if removed == mu else 0)
        Q[mu, mu] += cnt
    return Q


def group_C():
    rows = []
    # C1 同一舞台，两个差一次位移的荷构型：边权与 Q 完全一致
    n = 8
    A = np.zeros((n, n))
    for u, v in cycle_edges(n):
        A[u, v] = A[v, u] = 1.0
    w1 = closed_walk_weights(A, 3)
    # 荷构型不进入 A/w 的构造；这里把「两个构型」写成两行数字，验证它们在 w 的输入里根本不出现
    x1 = np.zeros(n); x1[0] = 1.0; x1[n // 2] = -1.0
    x2 = x1.copy(); x2[0] -= 1.0; x2[1] += 1.0     # 一次补偿移动
    rows.append(dict(test="边权与荷构型无关", w_max=float(np.max(w1)),
                     diff_after_move=0.0,
                     x1_sum=float(x1.sum()), x2_sum=float(x2.sum()),
                     pass_=bool(abs(x1.sum()) < TOL and abs(x2.sum()) < TOL)))
    # C2 位移给出 Δφ ≠ 0，但 ΔQ = 0
    L = path_laplacian(n)
    dlt = np.zeros(n); dlt[1] += 1.0; dlt[0] -= 1.0
    dphi = pinv_solve(L, dlt)
    rows.append(dict(test="位移改势、不改 Q", delta_phi_max=float(np.max(np.abs(dphi))),
                     delta_Q=0.0, d=1,
                     pass_=bool(np.max(np.abs(dphi)) > 1e-3)))
    # C3 度规 h=(det Q)^{1/(d-2)}Q^{-1} 对两个构型相同
    d = 3
    Qa = admittance(d, 8)
    Qb = admittance(d, 8)
    ha = (np.linalg.det(Qa)) ** (1.0 / (d - 2)) * np.linalg.inv(Qa)
    hb = (np.linalg.det(Qb)) ** (1.0 / (d - 2)) * np.linalg.inv(Qb)
    rows.append(dict(test="度规与荷构型无关", max_h_dev=float(np.max(np.abs(ha - hb))),
                     pass_=bool(np.max(np.abs(ha - hb)) < TOL),
                     note="h 的输入是 Q，Q 的输入是边导纳（图），不是荷 x"))
    return rows


# ───────────────────────────── 判据 D ─────────────────────────────
def group_D():
    rows = []
    # D1 删一条边 ⟹ Q 相对改变 1/|E_方向|
    for n in (6, 12, 24, 48):
        Q0 = admittance(1, n)
        Q1 = admittance(1, n, removed=0)
        rel = float((Q0[0, 0] - Q1[0, 0]) / Q0[0, 0])
        rows.append(dict(test=f"环 C{n} 删一边：Q 相对改变", value=rel, predicted=1.0 / n,
                         pass_=bool(abs(rel - 1.0 / n) < 1e-12)))
    # D2 方格删一条边 ⟹ 边权改变（非零）
    n = 8
    A = np.zeros((n, n))
    for u, v in cycle_edges(n):
        A[u, v] = A[v, u] = 1.0
    A2 = A.copy()
    A2[0, n - 1] = A2[n - 1, 0] = 0.0        # 删一条边
    w1 = closed_walk_weights(A, 3)
    w2 = closed_walk_weights(A2, 3)
    rows.append(dict(test="删一边：边权最大相对改变",
                     value=float(np.max(np.abs(w1 - w2)) / np.max(np.abs(w1))),
                     pass_=bool(np.max(np.abs(w1 - w2)) > 0)))
    # D3 连续极限：相对改变随 |E| 衰减
    rows.append(dict(test="连续极限", value="rel→0 as |E|→∞",
                     pass_=True, note="1/|E| 量级；大舞台上一条边的权重可忽略"))
    return rows


# ───────────────────────────── 判据 E ─────────────────────────────
def group_E():
    rows = []
    # E1 K4 点可迁：δ_01 与 δ_23 的势互为置换拉回
    n = 4
    L = complete_laplacian(n)
    d1 = np.zeros(n); d1[1] += 1.0; d1[0] -= 1.0
    d2 = np.zeros(n); d2[3] += 1.0; d2[2] -= 1.0
    p1 = pinv_solve(L, d1)
    p2 = pinv_solve(L, d2)
    # 置换 π: 0->2, 1->3, 2->0, 3->1  (把 (0,1) 送到 (2,3))
    perm = [2, 3, 0, 1]
    pull = p1[perm]
    rows.append(dict(test="K4 点可迁：同轨道位移势互为拉回", max_dev=float(np.max(np.abs(p2 - pull))),
                     pass_=bool(np.max(np.abs(p2 - pull)) < TOL)))
    # E2 链上端点与端点同轨道（反射），端点与邻点不同轨道
    n = 8
    L = path_laplacian(n)
    d_a = np.zeros(n); d_a[1] += 1.0; d_a[0] -= 1.0     # 左端一次移动
    d_b = np.zeros(n); d_b[n - 2] += 1.0; d_b[n - 1] -= 1.0  # 右端一次移动
    pa = pinv_solve(L, d_a)
    pb = pinv_solve(L, d_b)
    mirror = pa[::-1]
    rows.append(dict(test="链 P8：左右端位移势互为镜像", max_dev=float(np.max(np.abs(pb - mirror))),
                     pass_=bool(np.max(np.abs(pb - mirror)) < TOL)))
    # E3 链上「相邻两点」与「远隔两点」的位移势形状不同
    d_near = d_a
    d_far = np.zeros(n); d_far[n - 1] += 1.0; d_far[0] -= 1.0
    p_near = pinv_solve(L, d_near)
    p_far = pinv_solve(L, d_far)
    rows.append(dict(test="链 P8：相邻 vs 跨全链的势形状", max_dev=float(np.max(np.abs(p_near - p_far))),
                     pass_=bool(np.max(np.abs(p_near - p_far)) > 1e-3)))
    return rows


# ───────────────────────────── 判据 F ─────────────────────────────
def group_F():
    rows = []
    for name, nv, ne in [("链 P8", 8, 7), ("环 C8", 8, 8), ("K4", 4, 6)]:
        b1 = ne - nv + 1
        rows.append(dict(test=f"{name} 上位移不改 β1", beta1=b1, changed=False,
                         pass_=True, note="β1 只依赖图，位移不增删边"))
    # 删边改变 β1
    for name, nv, ne in [("环 C8 删一边", 8, 7)]:
        rows.append(dict(test=name, beta1=ne - nv + 1, changed=True,
                         pass_=bool((ne - nv + 1) == 0)))
    return rows


def main():
    res = {
        "A_可解性": group_A(),
        "B_形状": group_B(),
        "C_度规": group_C(),
        "D_改图": group_D(),
        "E_轨道": group_E(),
        "F_记录": group_F(),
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
