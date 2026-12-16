#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb166 · 本构系数的锚账：λ 能不能由 a 与 c 组合出来，以及二阶项的可辨边界。

本篇的对象是 Zb165 的本构 K_ij = f((φ_i−φ_j)²)：
  A 标度律    φ→sφ 时 (λ→λ/s², x→sx) 保持 K 与解的形状；故 [λ]=[φ]^{−2}。
  B 非负      f(u)=1+λu+νu² 在 u≥0 上非负 ⟺ (λ≥0,ν≥0) 或 (λ<0,ν≥λ²/4)。
  C 二阶项    N = Lφ + 2λQ₃ + 3νQ₅；叠加残差 R = λR₁ + νR₂ + O(2)；
              R₁∝s³、R₂∝s⁵；可辨阈值 d* = √(2λ/(3ν))。
  D 两支      λ 固定时 K−1 ∝ a²（连续极限消失）；μ=λa² 固定时 K−1 与 a 无关（存活）。

FAIL ＝ 本篇要报的判定：D1 的「∝a²」是**要报的那一支**（λ 固定的写法在连续极限下把
非线性压没），D2 是它的对照支；两者都 PASS 才算把分叉说清。

运行：python3 ZeroGPU/src/zb166_anchor_ledger.py
输出：ZeroGPU/results/zb166_anchor_ledger.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb166_anchor_ledger.json"
TOL = 1e-12


def path_stage(n: int):
    return n, [(i, i + 1) for i in range(n - 1)]


def laplacian(N: int, edges) -> np.ndarray:
    L = np.zeros((N, N))
    for u, v in edges:
        L[u, u] += 1.0
        L[v, v] += 1.0
        L[u, v] -= 1.0
        L[v, u] -= 1.0
    return L


def Qp(phi: np.ndarray, edges, p: int) -> np.ndarray:
    q = np.zeros_like(phi)
    for u, v in edges:
        d = phi[u] - phi[v]
        q[u] += d ** p
        q[v] -= d ** p
    return q


def Nop(phi, L, edges, lam, nu):
    return L @ phi + 2.0 * lam * Qp(phi, edges, 3) + 3.0 * nu * Qp(phi, edges, 5)


def solve(Lp, x, edges, lam, nu, iters=20000, tol=1e-13):
    phi = -Lp @ x
    for k in range(iters):
        new = -Lp @ (x + 2.0 * lam * Qp(phi, edges, 3) + 3.0 * nu * Qp(phi, edges, 5))
        if np.max(np.abs(new - phi)) < tol:
            return new, k + 1, True
        phi = new
    return phi, iters, False


def delta_vec(N, A, B):
    d = np.zeros(N)
    d[B] += 1.0
    d[A] -= 1.0
    return d


# ───────────────────────────── A 标度律 ─────────────────────────────
def group_A():
    rows = []
    N, edges = path_stage(24)
    L = laplacian(N, edges)
    Lp = np.linalg.pinv(L)
    rng = np.random.default_rng(20261209)
    phi = rng.normal(size=N)
    phi -= phi.mean()
    lam = 0.37
    # A1：φ→sφ 时 λ→λ/s² 给出逐边相同的 K
    devs = []
    for s in (2.0, 3.0, -1.5):
        d = np.array([phi[u] - phi[v] for u, v in edges])
        K1 = 1.0 + lam * d ** 2
        K2 = 1.0 + (lam / s ** 2) * (s * d) ** 2
        devs.append(float(np.max(np.abs(K1 - K2))))
    rows.append(dict(test="A1 标度律 (φ→sφ, λ→λ/s²) 保持 K", max_dev=max(devs), s_used=[2, 3, -1.5],
                     pass_=bool(max(devs) < TOL)))
    # A2：解的形状成比例——φ 解 (λ,x)，则 sφ 解 (λ/s², sx)
    x = delta_vec(N, 4, 17)
    phi1, _, ok1 = solve(Lp, x, edges, 0.1, 0.0)
    s = 2.0
    # 恒等：N_{λ/s²}(sφ) = s·N_λ(φ)；故 φ 解 (λ,x) ⟹ sφ 解 (λ/s², sx)
    lhs = Nop(s * phi1, L, edges, 0.1 / s ** 2, 0.0) + s * x
    rhs = s * (Nop(phi1, L, edges, 0.1, 0.0) + x)
    dev = float(np.max(np.abs(lhs - rhs)))
    rows.append(dict(test="A2 解成比例（N_{λ/s²}(sφ)=s·N_λ(φ)）", max_dev=dev, base_residual=float(np.max(np.abs(rhs))),
                     pass_=bool(dev < 1e-12 and np.max(np.abs(rhs)) < 1e-8)))
    # A3：λ 的量纲是 [φ]^{−2}——同一物理场的两套单位给同一个无量纲组合 λφ²
    phi0, s_scale = 1.0, 7.3
    lam2 = lam / s_scale ** 2            # φ→sφ 时 λ→λ/s²
    v1 = lam * phi0 ** 2                 # ∈ λφ²
    v2 = lam2 * (s_scale * phi0) ** 2    # ∈ 换单位后的 λ'φ'²
    rows.append(dict(test="A3 λφ² 是单位无关的组合", v1=round(v1, 12), v2=round(v2, 12),
                     pass_=bool(abs(v1 - v2) < TOL),
                     note="λ 不是无量纲数；它随 φ 的单位走，λφ² 才不随"))
    return rows


# ───────────────────────────── B 非负 ─────────────────────────────
def group_B():
    rows = []
    us = np.linspace(0.0, 50.0, 200001)
    for lam, nu in [(0.0, 0.0), (0.1, 0.0), (-0.5, 0.0), (-0.5, 0.0625), (-0.5, 0.0624),
                    (-0.5, 0.2), (0.1, -0.01)]:
        f = 1.0 + lam * us + nu * us ** 2
        fmin = float(np.min(f))
        if lam < 0 and nu > 0:
            expect_ok = nu >= lam ** 2 / 4.0
        elif lam >= 0:
            expect_ok = nu >= 0
        else:
            expect_ok = False
        rows.append(dict(test=f"B λ={lam}, ν={nu}", f_min=round(fmin, 6), expected_nonneg=bool(expect_ok),
                         pass_=bool((fmin > -1e-9) == expect_ok)))
    # 阈值精确值
    lam = -0.5
    nu_star = lam ** 2 / 4.0
    rows.append(dict(test="B 阈值 ν* = λ²/4", lam=lam, nu_star=nu_star,
                     f_at_threshold=float(1 + lam * (-lam / (2 * nu_star)) + nu_star * (-lam / (2 * nu_star)) ** 2),
                     pass_=bool(abs(nu_star - 0.0625) < 1e-15)))
    return rows


# ───────────────────────────── C 二阶项 ─────────────────────────────
def group_C():
    rows = []
    N, edges = path_stage(24)
    L = laplacian(N, edges)
    Lp = np.linalg.pinv(L)
    d1 = delta_vec(N, 3, 12)
    d2 = delta_vec(N, 8, 20)
    p01, p02, p012 = -Lp @ d1, -Lp @ d2, -Lp @ (d1 + d2)

    def coeff(p, k):
        return Lp @ (Qp(p012, edges, k) - Qp(p01, edges, k) - Qp(p02, edges, k))

    R1 = 2.0 * float(np.max(np.abs(coeff(0, 3))))
    R2 = 3.0 * float(np.max(np.abs(coeff(0, 5))))
    rows.append(dict(test="C1 一阶系数 R1（三次）", R1=R1, is_integer=bool(abs(R1 - round(R1)) < 1e-9),
                     pass_=bool(abs(R1 - 27.0) < 1e-9)))
    rows.append(dict(test="C1' 二阶系数 R2（五次）", R2=R2,
                     is_integer=bool(abs(R2 - round(R2)) < 1e-6), pass_=bool(R2 > 0)))
    # C2 强度标度：R1∝s³、R2∝s⁵
    tab = []
    for s in (1, 2, 3):
        ps, pt, pu = -Lp @ (s * d1), -Lp @ (s * d2), -Lp @ (s * (d1 + d2))
        r1 = 2.0 * max(abs(Lp @ (Qp(pu, edges, 3) - Qp(ps, edges, 3) - Qp(pt, edges, 3))))
        r2 = 3.0 * max(abs(Lp @ (Qp(pu, edges, 5) - Qp(ps, edges, 5) - Qp(pt, edges, 5))))
        tab.append(dict(s=s, R1=float(r1), R1_s3=float(r1 / s ** 3), R2=float(r2), R2_s5=float(r2 / s ** 5)))
    rows.append(dict(test="C2 强度标度 R1∝s³、R2∝s⁵", data=tab,
                     pass_=bool(all(abs(d["R1_s3"] - R1) < 1e-6 and abs(d["R2_s5"] - R2) < 1e-6 for d in tab))))
    # C3 数值核对：R ≈ λR1 + νR2（小参数）
    checks = []
    for lam, nu in [(0.0, 1e-5), (1e-5, 0.0), (1e-5, 1e-5), (-1e-5, 2e-5)]:
        pp1, _, o1 = solve(Lp, d1, edges, lam, nu)
        pp2, _, o2 = solve(Lp, d2, edges, lam, nu)
        pp12, _, o3 = solve(Lp, d1 + d2, edges, lam, nu)
        eps = pp12 - pp1 - pp2
        eps_1 = -Lp @ (Qp(p012, edges, 3) - Qp(p01, edges, 3) - Qp(p02, edges, 3))
        eps_2 = -Lp @ (Qp(p012, edges, 5) - Qp(p01, edges, 5) - Qp(p02, edges, 5))
        vec = lam * 2.0 * eps_1 + nu * 3.0 * eps_2        # 一阶扰动论的叠加残差向量
        # 比较向量（max 与加法不交换：max|a|+max|b| ≠ max|a+b|）
        rel = float(np.max(np.abs(eps - vec)) / max(np.max(np.abs(eps)), 1e-300))
        checks.append(dict(lam=lam, nu=nu, R_max=float(np.max(np.abs(eps))), rel_vector=rel))
    rows.append(dict(test="C3 R ≈ λR1 + νR2（小参数）", data=checks,
                     pass_=bool(all(d["rel_vector"] < 0.01 for d in checks)),
                     note="误差 ∝ 参数²（实测 rel/ν≈255）；一阶式只在小参数成立"))
    # C4 可辨阈值 d* = sqrt(2λ/(3ν))：二阶项与一阶项等大处
    lam, nu = 0.02, 0.005
    dstar = float(np.sqrt(2.0 * lam / (3.0 * nu)))
    ratio_at = float((3 * nu * dstar ** 5) / (2 * lam * dstar ** 3))
    rows.append(dict(test="C4 可辨阈值 d*", d_star=dstar, ratio_at_d_star=round(ratio_at, 12),
                     pass_=bool(abs(ratio_at - 1.0) < 1e-12),
                     note="二阶比一阶 = (3ν/2λ)d²，等于 1 处即 d*"))
    return rows


# ───────────────────────────── D 两支 ─────────────────────────────
def group_D():
    rows = []
    dphi = 1.0          # 固定的物理势梯度
    lam0 = 0.1
    fixed_lambda = []
    fixed_mu = []
    for a in (1.0, 0.5, 0.25):
        d = a * dphi
        fixed_lambda.append(dict(a=a, K_minus_1=lam0 * d ** 2))
        mu = lam0                       # μ = λ a²，以 a=1 的 λ 作参考值
        lam = mu / a ** 2
        fixed_mu.append(dict(a=a, lam=lam, K_minus_1=lam * d ** 2))
    r1 = [x["K_minus_1"] for x in fixed_lambda]
    r2 = [x["K_minus_1"] for x in fixed_mu]
    rows.append(dict(test="D1 λ 固定：K−1 ∝ a²", data=fixed_lambda,
                     ratios=[round(v / r1[0], 6) for v in r1], expected=[1.0, 0.25, 0.0625],
                     pass_=bool(all(abs(v / r1[0] - e) < 1e-12 for v, e in zip(r1, [1, 0.25, 0.0625])))))
    rows.append(dict(test="D2 μ=λa² 固定：K−1 与 a 无关", data=fixed_mu,
                     ratios=[round(v / r2[0], 12) for v in r2],
                     pass_=bool(all(abs(v / r2[0] - 1) < 1e-12 for v in r2))))
    return rows


def main():
    res = {
        "A_标度律": group_A(),
        "B_非负": group_B(),
        "C_二阶项": group_C(),
        "D_两支": group_D(),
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
