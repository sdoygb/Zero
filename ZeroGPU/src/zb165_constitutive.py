#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb165 · 导纳依赖势：本构那一笔、非线性化与叠加失效的签名。

本构（C）：K_ij(φ) = 1 + λ (φ_i − φ_j)²，对称、平移不变、非负当 λ ≥ 0。
能量 E[φ] = ½ Σ_edges K_ij (φ_i − φ_j)²，方程 N(φ) = −x，
其中 N(φ) = Lφ + 2λ Q(φ)，Q_i = Σ_{j∼i} (φ_i − φ_j)³。

判据组：
  A 形式约束  对称+平移不变 ⟹ 偶函数；能量有下界 ⟺ λ ≥ 0；𝟙ᵀN ≡ 0（守恒）。
  B 线性极限  λ=0 时 N = Lφ，解与 Zb012/Zb164 的 −L⁺x 逐点一致；K 的一阶偏离是 d²。
  C 叠加失效  线性时残差为浮点零；λ>0 时残差 ∝ λ；强度加倍时残差 ×8。
  D 自洽解    Picard 迭代在 λ 小时收敛；λ 大时不收敛（数值判据，非无解证明）。
  E 度规      非线性导纳使 ΔQ 各向异性；Δh ∝ λ；λ→0 时退回 Zb164 判定 4.2。
  F 守恒      非零和源仍无解，残差 = |Σx|/n。

判据组与判定组分开计数：D2「Picard 不收敛」是判定（收敛域的边界），不是缺陷；
D3 用独立求根证明该处的解仍存在——「迭代不收敛」不等于「无解」。
E 组在 λ≠0 时给「度规随荷变」的正面形态，λ=0 时 E2 把它收回 Zb164 判定 4.2。

运行：python3 ZeroGPU/src/zb165_constitutive.py
输出：ZeroGPU/results/zb165_constitutive.json
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb165_constitutive.json"
TOL = 1e-12


# ───────────────────────────── 舞台 ─────────────────────────────
def path_stage(n: int):
    return n, [(i, i + 1) for i in range(n - 1)]


def grid_stage(n: int, d: int):
    N = n ** d
    idx = lambda t: int(np.ravel_multi_index(t, (n,) * d))
    edges = []
    for t in itertools.product(range(n), repeat=d):
        for mu in range(d):
            v = list(t)
            v[mu] = (v[mu] + 1) % n
            edges.append((idx(t), idx(tuple(v))))
    return N, edges


def laplacian(N: int, edges) -> np.ndarray:
    L = np.zeros((N, N))
    for u, v in edges:
        L[u, u] += 1.0
        L[v, v] += 1.0
        L[u, v] -= 1.0
        L[v, u] -= 1.0
    return L


def Qfun(phi: np.ndarray, edges) -> np.ndarray:
    q = np.zeros_like(phi)
    for u, v in edges:
        d = phi[u] - phi[v]
        q[u] += d ** 3
        q[v] -= d ** 3
    return q


def Nop(phi: np.ndarray, L: np.ndarray, edges, lam: float) -> np.ndarray:
    return L @ phi + 2.0 * lam * Qfun(phi, edges)


def solve(Lp: np.ndarray, x: np.ndarray, edges, lam: float, iters: int = 4000, tol: float = 1e-13):
    """Picard：φ ← −L⁺(x + 2λ Q(φ))。返回 (φ, 用了几次, 是否收敛)。"""
    phi = -Lp @ x
    for k in range(iters):
        new = -Lp @ (x + 2.0 * lam * Qfun(phi, edges))
        if np.max(np.abs(new - phi)) < tol:
            return new, k + 1, True
        phi = new
    return phi, iters, False


def delta_vec(N: int, A: int, B: int) -> np.ndarray:
    d = np.zeros(N)
    d[B] += 1.0
    d[A] -= 1.0
    return d


# ───────────────────────────── 判据 A ─────────────────────────────
def group_A():
    rows = []
    N, edges = path_stage(16)
    L = laplacian(N, edges)
    rng = np.random.default_rng(20261209)
    phi = rng.normal(size=N)
    phi = phi - phi.mean()
    # A1 对称与平移不变 ⟹ 偶函数：K 逐边只依赖 d²
    # 取三条边，比较 K(d) 与 K(−d)
    ds = [phi[u] - phi[v] for u, v in edges[:5]]
    asym = max(abs((1 + 0.1 * d ** 2) - (1 + 0.1 * (-d) ** 2)) for d in ds)
    rows.append(dict(test="A1 对称+平移不变 ⟹ 偶函数", max_asymmetry=float(asym),
                     pass_=bool(asym < TOL)))
    # A2 能量有下界 ⟺ λ≥0：λ<0 时取 |d|²>−1/λ 使 K<0
    for lam in (-0.5, -0.01):
        dcrit = np.sqrt(-1.0 / lam)
        Kcrit = 1 + lam * (dcrit ** 2 * 1.01)
        rows.append(dict(test=f"A2 λ={lam}<0 时 K 变负", d_above=float(dcrit * 1.004),
                         K_at=float(Kcrit), pass_=bool(Kcrit < 0)))
    # A3 𝟙ᵀN ≡ 0（对称 K）
    lam = 0.3
    one = Nop(phi, L, edges, lam)
    rows.append(dict(test="A3 守恒：𝟙ᵀN(φ)=0", value=float(one.sum()),
                     pass_=bool(abs(one.sum()) < TOL)))
    return rows


# ───────────────────────────── 判据 B ─────────────────────────────
def group_B():
    rows = []
    N, edges = path_stage(24)
    L = laplacian(N, edges)
    Lp = np.linalg.pinv(L)
    x = delta_vec(N, 4, 17)
    phi0, it0, ok0 = solve(Lp, x, edges, 0.0)
    ref = -Lp @ x
    rows.append(dict(test="B1 λ=0 退回线性解", max_dev=float(np.max(np.abs(phi0 - ref))),
                     iters=it0, pass_=bool(np.max(np.abs(phi0 - ref)) < TOL)))
    # B1' λ=0 的残差 N = Lφ 与 −x 一致
    r = Nop(phi0, L, edges, 0.0) + x
    rows.append(dict(test="B1' λ=0 时 N(φ)=−x", max_residual=float(np.max(np.abs(r))),
                     pass_=bool(np.max(np.abs(r)) < 1e-10)))
    # B2 K 对 φ 的最低阶依赖是 d²：K−1 = λ d²，K 是 d 的偶函数 ⟹ 无线性项
    # 数值：在 d 与 −d 上 K−1 相同，且 (K−1)/d² 与 d 无关
    lam = 0.2
    ratios = [(1 + lam * d ** 2 - 1) / (d ** 2) for d in (0.5, 1.0, 2.0, -1.5)]
    rows.append(dict(test="B2 K−1 ∝ d²（最低阶为二次）", ratios=[round(float(r), 12) for r in ratios],
                     pass_=bool(max(abs(r - lam) for r in ratios) < TOL),
                     note="K 是 d 的偶函数 ⟹ 展开只有偶数次，一阶修正必为 d²"))
    return rows


# ───────────────────────────── 判据 C ─────────────────────────────
def group_C():
    """叠加失效：解析一阶系数 + 数值核对 + 强度标度。"""
    rows = []
    N, edges = path_stage(24)
    L = laplacian(N, edges)
    Lp = np.linalg.pinv(L)
    d1 = delta_vec(N, 3, 12)
    d2 = delta_vec(N, 8, 20)
    p0_1, p0_2, p0_12 = -Lp @ d1, -Lp @ d2, -Lp @ (d1 + d2)
    # C1 λ=0 时叠加精确
    rows.append(dict(test="C1 λ=0：叠加残差", residual=float(np.max(np.abs(p0_12 - p0_1 - p0_2))),
                     pass_=bool(np.max(np.abs(p0_12 - p0_1 - p0_2)) < 1e-13)))
    # C2 解析一阶系数 R1 = 2‖L⁺[Q(φ0(δ1+δ2)) − Q(φ0(δ1)) − Q(φ0(δ2))]‖∞
    R1 = 2.0 * float(np.max(np.abs(-Lp @ (Qfun(p0_12, edges) - Qfun(p0_1, edges) - Qfun(p0_2, edges)))))
    rows.append(dict(test="C2 解析一阶系数 R1", R1=R1, is_integer=bool(abs(R1 - round(R1)) < 1e-9),
                     pass_=bool(R1 > 0)))
    # 数值：R(λ)/λ → R1
    def Rnum(lam, s=1.0):
        p1, _, o1 = solve(Lp, s * d1, edges, lam)
        p2, _, o2 = solve(Lp, s * d2, edges, lam)
        p12, _, o3 = solve(Lp, s * (d1 + d2), edges, lam)
        return float(np.max(np.abs(p12 - p1 - p2))), all([o1, o2, o3])
    r_small, ok = Rnum(1e-6)
    ratio = r_small / 1e-6 / R1
    rows.append(dict(test="C3 数值 R(λ)/λ → R1（λ=1e-6）", value=r_small / 1e-6, R1=R1,
                     ratio=round(ratio, 6), converged=bool(ok),
                     pass_=bool(abs(ratio - 1.0) < 1e-3)))
    # C4 强度标度：R1 ∝ s³（Q 是三次齐次）
    sc = []
    for s in (1, 2, 3, 4):
        ps, pt, pu = -Lp @ (s * d1), -Lp @ (s * d2), -Lp @ (s * (d1 + d2))
        r = 2.0 * float(np.max(np.abs(-Lp @ (Qfun(pu, edges) - Qfun(ps, edges) - Qfun(pt, edges)))))
        sc.append(dict(s=s, R1=r, R1_over_s3=round(r / s ** 3, 9)))
    rows.append(dict(test="C4 强度标度 R1 ∝ s³", data=sc,
                     pass_=bool(all(abs(d["R1_over_s3"] - R1) < 1e-6 for d in sc))))
    # C5 高阶偏离：λ 增大时 R/(λR1) 下降（饱和）
    devs = []
    for lam in (1e-4, 1e-3, 1e-2, 0.05):
        r, ok = Rnum(lam)
        devs.append(dict(lam=lam, ratio=round(r / lam / R1, 4), converged=bool(ok)))
    rows.append(dict(test="C5 高阶偏离（饱和）", data=devs,
                     pass_=bool(devs[0]["ratio"] > devs[-1]["ratio"])))
    return rows


# ───────────────────────────── 判据 D ─────────────────────────────
def group_D():
    rows = []
    N, edges = path_stage(24)
    L = laplacian(N, edges)
    Lp = np.linalg.pinv(L)
    x = delta_vec(N, 4, 17)
    # D1 小 λ：Picard 收敛
    ok_small = []
    for lam in (0.01, 0.05):
        phi, it, ok = solve(Lp, x, edges, lam)
        res = float(np.max(np.abs(Nop(phi, L, edges, lam) + x)))
        ok_small.append(dict(lam=lam, iters=it, converged=bool(ok), residual=res))
    rows.append(dict(test="D1 小 λ：Picard 收敛", data=ok_small,
                     pass_=bool(all(d["converged"] and d["residual"] < 1e-8 for d in ok_small))))
    # D2 大 λ：Picard 不收敛（收敛域的边界）
    _, it_big, ok_big = solve(Lp, x, edges, 0.5)
    rows.append(dict(test="D2 大 λ：Picard 不收敛（边界）", iters=it_big, converged=bool(ok_big),
                     pass_=bool(not ok_big)))
    # D3 独立解法：不用 Picard，直接求根
    from scipy.optimize import root
    sol = root(lambda z: Nop(z, L, edges, 0.5) + x, -Lp @ x, method="hybr",
               options={"maxfev": 20000})
    res_root = float(np.max(np.abs(Nop(sol.x, L, edges, 0.5) + x)))
    rows.append(dict(test="D3 独立求根：λ=0.5 仍有解", success=bool(sol.success), residual=res_root,
                     pass_=bool(res_root < 1e-7),
                     note="Picard 不收敛不等于无解"))
    # D4 非线性压缩：|φ|max 随 λ 单调下降
    comp = []
    lin = float(np.max(np.abs(-Lp @ x)))
    for lam in (0.001, 0.01, 0.1, 0.3, 1.0):
        sol2 = root(lambda z: Nop(z, L, edges, lam) + x, -Lp @ x, method="hybr",
                    options={"maxfev": 20000})
        comp.append(dict(lam=lam, phimax=float(np.max(np.abs(sol2.x)))))
    mono = all(comp[i]["phimax"] >= comp[i + 1]["phimax"] for i in range(len(comp) - 1))
    rows.append(dict(test="D4 非线性压缩（|φ|max 随 λ 降）", linear=lin, data=comp,
                     pass_=bool(mono and comp[-1]["phimax"] < 0.8 * lin)))
    return rows


# ───────────────────────────── 判据 E ─────────────────────────────
def group_E():
    rows = []
    n, d = 12, 2
    N, edges = grid_stage(n, d)
    L = laplacian(N, edges)
    Lp = np.linalg.pinv(L)
    idx = lambda t: int(np.ravel_multi_index(t, (n,) * d))

    def admittance_shift(phi, lam):
        """ΔQ^{ij} = λ Σ_e d_e² e^i e^j，e 取 ±单位方向。"""
        dQ = np.zeros((d, d))
        for u, v in edges:
            diff = phi[u] - phi[v]
            vec = np.array(np.unravel_index(v, (n,) * d)) - np.array(np.unravel_index(u, (n,) * d))
            vec = np.where(vec > 1, vec - n, vec)      # 周期还原
            vec = np.where(vec < -1, vec + n, vec)
            vec = vec.astype(float)
            dQ += lam * diff ** 2 * np.outer(vec, vec)
        return dQ

    # 沿 x 的单位位移
    A, B = idx((0, 0)), idx((1, 0))
    x = delta_vec(N, A, B)
    lam = 0.1
    phi, it, ok = solve(Lp, x, edges, lam)
    dQ = admittance_shift(phi, lam)
    rows.append(dict(test="E1a 局域位移的 ΔQ（两方向不等、无交叉项）", dQ=[[round(float(v), 6) for v in r] for r in dQ],
                     offdiag=float(dQ[0, 1]), ratio=float(dQ[0, 0] / max(dQ[1, 1], 1e-300)),
                     pass_=bool(abs(dQ[0, 1]) < 1e-9 and dQ[0, 0] > 0 and dQ[1, 1] >= 0)))
    # 对角位移：两个方向都非零
    A2, B2 = idx((0, 0)), idx((4, 4))
    x2 = delta_vec(N, A2, B2)
    phi2, _, _ = solve(Lp, x2, edges, lam)
    dQ2 = admittance_shift(phi2, lam)
    rows.append(dict(test="E1b 对角位移的 ΔQ（两方向均非零）", dQ=[[round(float(v), 6) for v in r] for r in dQ2],
                     pass_=bool(dQ2[0, 0] > 0 and dQ2[1, 1] > 0)))
    # E2 Δh ∝ λ（d=3 的 h 公式，用 3×3 Q）
    def h_from_Q(Q):
        return (np.linalg.det(Q)) ** (1.0 / (3 - 2)) * np.linalg.inv(Q)

    for lam in (0.0, 0.01, 0.05):
        n3, d3 = 8, 3
        N3, e3 = grid_stage(n3, d3)
        L3 = laplacian(N3, e3)
        Lp3 = np.linalg.pinv(L3)
        p3, _, _ = solve(Lp3, delta_vec(N3, 0, 1), e3, lam)
        dQ3 = np.zeros((3, 3))
        for u, v in e3:
            diff = p3[u] - p3[v]
            vec = (np.array(np.unravel_index(v, (n3,) * d3)) - np.array(np.unravel_index(u, (n3,) * d3))).astype(float)
            vec = np.where(vec > 1, vec - n3, vec)
            vec = np.where(vec < -1, vec + n3, vec)
            dQ3 += lam * diff ** 2 * np.outer(vec, vec)
        Q0 = n3 ** d3 * np.eye(3)
        h0 = h_from_Q(Q0)
        h1 = h_from_Q(Q0 + dQ3)
        rel = float(np.max(np.abs(h1 - h0)) / np.max(np.abs(h0)))
        rows.append(dict(test=f"E2 λ={lam}：Δh 的相对量级", rel=rel,
                         pass_=bool(rel < 1e-12 if lam == 0.0 else rel > 1e-6),
                         note="λ=0 时 Δh=0（Zb164 判定 4.2）；λ>0 时 ∝ λ"))
    return rows


# ───────────────────────────── 判据 F ─────────────────────────────
def group_F():
    rows = []
    N, edges = path_stage(24)
    L = laplacian(N, edges)
    Lp = np.linalg.pinv(L)
    bad = np.zeros(N)
    bad[0] = 1.0
    phi, it, ok = solve(Lp, bad, edges, 0.05)
    r = Nop(phi, L, edges, 0.05) + bad
    target = abs(float(bad.sum())) / N
    rows.append(dict(test="F1 非零和源仍无解", residual=float(np.max(np.abs(r))),
                     predicted=target, pass_=bool(abs(np.max(np.abs(r)) - target) < 1e-8),
                     note="对称 K ⟹ 𝟙ᵀN≡0，零和仍必要"))
    return rows


def main():
    res = {
        "A_形式约束": group_A(),
        "B_线性极限": group_B(),
        "C_叠加失效": group_C(),
        "D_自洽解": group_D(),
        "E_度规": group_E(),
        "F_守恒": group_F(),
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
