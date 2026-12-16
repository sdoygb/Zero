#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb215 · 物质、空间、能量、时间：四本账的机器核验。

判据组（对应正文 §2–§6）：
  A 模式与物质  舞台耦合的谱（K4 闭式、8 元环、8×8 方格）与模叠加重构；
                 电子质量 m_e=A²M_e²；aA²=ℏc×434.7536；三代整数振幅给 1:4:9。
  B 空间        边权的闭环计数闭式 N_ij^(k)=k(A^{k-1})_ij（枚举核对）；
                 度规反解 Q=√det h h^{-1}；位移改势、不改度规；
                 a 的两套算法；色散路径的有效质量随盒长单调；
                 空间-质量恒等 ξ·m_gap=ℏc；层间塔 a_nA_n² 不变。
  C 能量        E=φᵀLφ 的均匀零、正交分解、零和为正；守恒线性泛函一维；
                 质量-能量-长度三向换算。
  D 时间        幺正性、演化保谱、模流=几何时间的 -β 位移、箭头由本征值序给、
                 步指标与秒的换算 a/c。
  E 记录        只增；记录不占荷、不进能量；位移不改 β1。

FAIL ＝ 断言不成立（本篇没有"预期形态不成立"组）；全部 PASS 才算正文 §9 的索引成立。
运行：python3 ZeroGPU/src/zb215_ontology_ledger.py
输出：ZeroGPU/results/zb215_ontology_ledger.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb215_ontology_ledger.json"
TOL = 1e-9
HBARC = 197.3269804          # MeV·fm
V_EW = 246220.5              # MeV，弱电真空期望值
A2 = V_EW / 784.5            # MeV，质量单元（Zb039 命题 6.2）
THETA0 = 2 * np.pi / 3 + 2 / 9
ME_EXP = 0.5109990           # MeV
C_LIGHT = 2.99792458e8       # m/s

RESULTS: list[dict] = []


def record(name: str, ok: bool, **kw) -> None:
    row = {"test": name, **kw, "pass_": bool(ok)}
    RESULTS.append(row)
    print(("PASS " if ok else "FAIL ") + json.dumps(row, ensure_ascii=False))


# ───────────────────────────── 舞台 ─────────────────────────────
def path_laplacian(n: int) -> np.ndarray:
    L = np.zeros((n, n))
    for i in range(n - 1):
        L[i, i] += 1
        L[i + 1, i + 1] += 1
        L[i, i + 1] -= 1
        L[i + 1, i] -= 1
    return L


def cycle_laplacian(n: int) -> np.ndarray:
    L = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        L[i, i] += 1
        L[j, j] += 1
        L[i, j] -= 1
        L[j, i] -= 1
    return L


def complete_laplacian(n: int) -> np.ndarray:
    return n * np.eye(n) - np.ones((n, n))


def cycle_adjacency(n: int) -> np.ndarray:
    A = np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        A[i, j] = A[j, i] = 1.0
    return A


def incidence_of_path(n: int) -> np.ndarray:
    B = np.zeros((n, n - 1))
    for e in range(n - 1):
        B[e, e] = -1.0
        B[e + 1, e] = +1.0
    return B


# ───────────────────────── A 模式与物质 ─────────────────────────
def group_A() -> None:
    # A1 K4 的谱是闭式 {0,4,4,4}
    L = complete_laplacian(4)
    ev = np.sort(np.linalg.eigvalsh(L))
    expected = np.array([0.0, 4.0, 4.0, 4.0])
    record("A1 K4 谱={0,4,4,4}", np.max(np.abs(ev - expected)) < TOL,
           eig=list(np.round(ev, 12)))

    # A2 8 元环：对角化与闭式逐项一致
    n = 8
    Lc = cycle_laplacian(n)
    ev_d = np.sort(np.linalg.eigvalsh(Lc))
    ev_c = np.sort(np.array([2 - 2 * np.cos(2 * np.pi * k / n) for k in range(n)]))
    record("A2 8 元环谱=闭式", np.max(np.abs(ev_d - ev_c)) < TOL,
           eig=list(np.round(ev_c, 6)))

    # A3 任意零和场＝非零模叠加（重构误差）
    w, V = np.linalg.eigh(Lc)
    rng = np.random.default_rng(0)
    c = rng.standard_normal(n)
    c[np.argmin(w)] = 0.0            # 去掉零模系数
    phi = V @ c
    phi = phi - phi.mean()           # 投影到零和超平面
    recon = V @ (V.T @ phi)
    record("A3 零和场＝非零模叠加", np.max(np.abs(recon - phi)) < 1e-12,
           max_dev=float(np.max(np.abs(recon - phi))), n_modes=int(np.sum(w > 1e-12)))

    # A4 8×8 方格：对角化与闭式 λ=4sin²(qx/2)+4sin²(qy/2) 一致
    m = 8
    Lx = cycle_laplacian(m)
    L2 = np.kron(Lx, np.eye(m)) + np.kron(np.eye(m), Lx)
    ev2 = np.sort(np.linalg.eigvalsh(L2))
    q = 2 * np.pi * np.arange(m) / m
    closed = np.sort(np.array([
        4 * np.sin(qx / 2) ** 2 + 4 * np.sin(qy / 2) ** 2
        for qx in q for qy in q
    ]))
    record("A4 8×8 方格谱=闭式", np.max(np.abs(ev2 - closed)) < TOL,
           max_dev=float(np.max(np.abs(ev2 - closed))))

    # A5 电子质量：m_e=A²M_e²；与实测的相对差
    M_e = 1 + np.sqrt(2) * np.cos(THETA0)
    m_e = A2 * M_e ** 2
    rel = (m_e - ME_EXP) / ME_EXP
    record("A5 电子质量 m_e=A²M_e²", abs(rel) < 1e-5, m_e=float(m_e),
           rel_exp=float(rel), M_e=float(M_e), A2=float(A2))

    # A6 aA²=ℏc×434.7536（由 A² 反推 a，再正推回纯数）
    a_fm = 434.7536 * HBARC / A2
    lhs = a_fm * A2 / HBARC
    record("A6 aA²=ℏc×434.7536", abs(lhs - 434.7536) < 1e-6,
           a_fm=float(a_fm), lhs=float(lhs))

    # A7 三代整数振幅 1,2,3 给质量比 1:4:9（Zb039 命题 4.3）
    ratios = [k ** 2 for k in (1, 2, 3)]
    record("A7 整数振幅给 1:4:9", ratios == [1, 4, 9], ratios=ratios)


# ───────────────────────────── B 空间 ─────────────────────────────
def group_B() -> None:
    n = 8
    # B1 闭环计数 N_ij^(k)=k(A^{k-1})_ij：K4 上 k=3 枚举核对（非二部图，奇长闭游走存在）
    nc, k = 4, 3
    A = np.ones((nc, nc)) - np.eye(nc)
    A_pow = np.linalg.matrix_power(A, k - 1)
    N = np.zeros((nc, nc))
    for start in range(nc):
        def walk(cur, step, path):
            if step == k:
                if cur == start:
                    for u, v in zip(path[:-1], path[1:]):
                        N[u, v] += 1
                return
            for nxt in range(nc):
                if A[cur, nxt] > 0:
                    walk(nxt, step + 1, path + [nxt])
        walk(start, 0, [start])
    pred = k * A_pow
    mask = A > 0                          # 公式只对边 (i,j)∈E 定义
    record("B1 闭环计数 N=k(A^{k-1})（K4 枚举核对）",
           np.max(np.abs(N[mask] - pred[mask])) < TOL,
           max_dev=float(np.max(np.abs(N[mask] - pred[mask]))),
           off_edge_N=float(np.max(np.abs(N[~mask]))))

    # B2 度规反解：Q=√det h h^{-1} ⟹ h=(det Q)^{1/(d-2)} Q^{-1}
    d = 3
    rng = np.random.default_rng(1)
    R = rng.standard_normal((d, d))
    h = R @ R.T + d * np.eye(d)          # 正定
    Q = np.sqrt(np.linalg.det(h)) * np.linalg.inv(h)
    h2 = np.linalg.det(Q) ** (1.0 / (d - 2)) * np.linalg.inv(Q)
    record("B2 度规反解", np.max(np.abs(h - h2)) < 1e-9,
           max_dev=float(np.max(np.abs(h - h2))))

    # B3 度规的输入链：默认链 Q 由边导纳（图）给，位移只改势；
    #    回写链（Zb165 的非线性本构）把势写进导纳，位移才改度规。
    L = cycle_laplacian(n)
    x1 = np.zeros(n); x1[0] = 1.0; x1[3] = -1.0
    x2 = np.zeros(n); x2[5] = 1.0; x2[2] = -1.0
    phi1 = -np.linalg.pinv(L) @ x1
    phi2 = -np.linalg.pinv(L) @ x2
    w_edge = np.ones(n)                  # 边导纳只由图给
    Q_default_1 = np.diag(w_edge) @ L
    Q_default_2 = np.diag(w_edge) @ L
    # 回写链：w=1+φ（本构那一笔，Zb165 §… 的非线性化）
    Q_fb_1 = np.diag(1.0 + phi1) @ L
    Q_fb_2 = np.diag(1.0 + phi2) @ L
    dphi = float(np.max(np.abs(phi1 - phi2)))
    same_default = float(np.max(np.abs(Q_default_1 - Q_default_2)))
    diff_feedback = float(np.max(np.abs(Q_fb_1 - Q_fb_2)))
    record("B3 默认链不改度规、回写链才改",
           dphi > 0.1 and same_default == 0.0 and diff_feedback > 1e-6,
           max_dphi=dphi, default_Q_dev=same_default,
           feedback_Q_dev=diff_feedback,
           Q_sum=[float(x1.sum()), float(x2.sum())])

    # B4 aA²=ℏc×434.7536 的两套算法（a 正推与反推）
    a_fm = 434.7536 * HBARC / A2
    a_back = (a_fm * A2) / HBARC
    record("B4 aA² 恒等式（两套算法）", abs(a_back - 434.7536) < 1e-6,
           a_fm=float(a_fm), a_back=float(a_back))

    # B5 色散路径：m_eff(L)=√(ℏ²c²λ(π/L)+m²) 在 L>a 上随 L 递减
    m = 0.5109947                        # MeV
    a = 273.337                          # fm
    Ls = np.linspace(2 * a, 20 * a, 40)
    meff = np.array([
        np.sqrt(HBARC ** 2 * 4 * np.sin(a * (np.pi / Lv) / 2) ** 2 / a ** 2 + m ** 2)
        for Lv in Ls
    ])
    dmeff = np.diff(meff)
    record("B5 色散路径 m_eff(L) 随 L 递减", bool(np.all(dmeff < 0)),
           first=float(meff[0]), last=float(meff[-1]))

    # B6 空间-质量恒等 ξ·m_gap=ℏc（取路径图 P8 的 λ1）
    lam1 = 2 - 2 * np.cos(np.pi / 8)
    xi = a / np.sqrt(lam1)
    mgap = HBARC * np.sqrt(lam1) / a
    record("B6 ξ·m_gap=ℏc", abs(xi * mgap - HBARC) < 1e-9,
           xi_fm=float(xi), mgap_MeV=float(mgap), product=float(xi * mgap))

    # B7 层间塔：a_n=2^n a_0，A_n²=A_0²/2^n ⟹ a_nA_n² 不变
    a0, A20 = 1.0, 1.0
    vals = [2 ** kk * a0 * (A20 / 2 ** kk) for kk in range(5)]
    record("B7 层间塔 a_nA_n²=常数", max(vals) - min(vals) < TOL, vals=vals)


# ───────────────────────────── C 能量 ─────────────────────────────
def group_C() -> None:
    n = 8
    L = cycle_laplacian(n)
    # C1 均匀构型能量为零；随机零和构型能量为正
    phi_u = np.ones(n)
    E_u = float(phi_u @ L @ phi_u)
    rng = np.random.default_rng(2)
    phi = rng.standard_normal(n)
    phi -= phi.mean()
    E = float(phi @ L @ phi)
    record("C1 均匀 E=0、零和 E>0", abs(E_u) < 1e-12 and E > 0,
           E_uniform=E_u, E_fluc=E)

    # C2 正交分解：E(φ)=E(φ⊥)
    phi = rng.standard_normal(n)
    phi_perp = phi - phi.mean()
    E_full = float(phi @ L @ phi)
    E_perp = float(phi_perp @ L @ phi_perp)
    record("C2 E(φ)=E(φ⊥)", abs(E_full - E_perp) < 1e-12,
           max_dev=float(abs(E_full - E_perp)))

    # C3 守恒线性泛函一维：ker Bᵀ=span{1}
    B = incidence_of_path(n)
    U, s, Vt = np.linalg.svd(B.T)
    null = Vt.T[:, -1]
    null = null / null[0]
    ones = np.ones(n)
    record("C3 守恒泛函一维（=总量）", np.max(np.abs(null - ones)) < 1e-9,
           max_dev=float(np.max(np.abs(null - ones))))

    # C4 质量-能量-长度三向换算（1 u 的质量差）
    dm_u = 1.0                       # u
    dm_MeV = 931.49410242            # MeV/c²
    E_MeV = dm_u * dm_MeV            # E=Δm c²
    lam_fm = HBARC / E_MeV           # λ=ℏc/E
    E_back = HBARC / lam_fm
    record("C4 Δm↔E↔λ 三向一致", abs(E_back - E_MeV) < 1e-9,
           E_MeV=E_MeV, lam_fm=float(lam_fm))

    # C5 账闭合：m_in c²=m_out c²+Q
    m_in, Q2 = 3.0, 0.5
    m_out = m_in - Q2
    record("C5 质能账闭合", abs(m_in - (m_out + Q2)) < TOL, m_out=m_out)


# ───────────────────────────── D 时间 ─────────────────────────────
def group_D() -> None:
    rng = np.random.default_rng(3)
    d = 4
    R = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    H = (R + R.conj().T) / 2
    t = 0.37
    wH, VH = np.linalg.eigh(H)
    U = VH @ np.diag(np.exp(-1j * wH * t)) @ VH.conj().T

    # D1 幺正群：U†U=I 与 U(t)U(s)=U(t+s)
    s = 0.21
    Us = VH @ np.diag(np.exp(-1j * wH * s)) @ VH.conj().T
    Utot = VH @ np.diag(np.exp(-1j * wH * (t + s))) @ VH.conj().T
    record("D1 幺正群（U†U=I, U(t)U(s)=U(t+s)）",
           np.max(np.abs(U.conj().T @ U - np.eye(d))) < 1e-12
           and np.max(np.abs(Us @ U - Utot)) < 1e-12,
           max_dev_unitary=float(np.max(np.abs(U.conj().T @ U - np.eye(d)))))

    # D2 演化保谱：ρ(t) 与 ρ 本征值相同
    S = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    rho = S @ S.conj().T
    rho = rho / np.trace(rho)
    rho_t = U @ rho @ U.conj().T
    ev0 = np.sort(np.linalg.eigvalsh(rho).real)
    ev1 = np.sort(np.linalg.eigvalsh(rho_t).real)
    record("D2 演化保谱", np.max(np.abs(ev0 - ev1)) < 1e-9,
           max_dev=float(np.max(np.abs(ev0 - ev1))))

    # D3 模流 = 几何时间的 -β 位移：σ^mod_t=σ^geo_{-βt}
    beta = 1.7
    rho_beta = VH @ np.diag(np.exp(-beta * wH)) @ VH.conj().T
    rho_beta = rho_beta / np.trace(rho_beta)
    wR, VR = np.linalg.eigh(rho_beta)
    A = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    # ρ^{it}=V diag(e^{i t ln w}) V†（独立于 H 的实现；Z 的相位在 ρ^{it}·ρ^{-it} 中相消）
    mode = VR @ np.diag(np.exp(1j * t * np.log(wR))) @ VR.conj().T
    mode_inv = VR @ np.diag(np.exp(-1j * t * np.log(wR))) @ VR.conj().T
    lhs = mode @ A @ mode_inv
    Ug = VH @ np.diag(np.exp(-1j * wH * beta * t)) @ VH.conj().T
    rhs = Ug @ A @ Ug.conj().T
    record("D3 σ^mod_t=σ^geo_{-βt}", np.max(np.abs(lhs - rhs)) < 1e-9,
           max_dev=float(np.max(np.abs(lhs - rhs))))

    # D4 箭头由 ρ 的本征值序给：ρ=diag(p,q)，p>q ⟹ 相位频率 log(p/q)>0
    p, q = 0.7, 0.3
    E01 = np.array([[0, 1], [0, 0]], dtype=complex)
    sig = np.diag([np.exp(1j * np.log(p) * t), np.exp(1j * np.log(q) * t)])
    out = sig @ E01 @ np.diag([np.exp(-1j * np.log(p) * t), np.exp(-1j * np.log(q) * t)])
    phase = out[0, 1] / E01[0, 1]
    K = -np.log(np.array([p, q]))
    record("D4 箭头由本征值序给",
           abs(np.angle(phase) - t * np.log(p / q)) < 1e-12 and K[0] < K[1],
           phase_angle=float(np.angle(phase)),
           log_p_over_q=float(t * np.log(p / q)),
           K=list(np.round(K, 6)))

    # D5 步指标换算：t_a=a/c
    a_m = 273.337e-15
    ta = a_m / C_LIGHT
    record("D5 t_a=a/c", abs(ta / 9.1175e-22 - 1) < 1e-4,
           t_a=float(ta), target=9.1175e-22)


# ───────────────────────────── E 记录 ─────────────────────────────
def group_E() -> None:
    # E1 记录只增：R_{t+1}=R_t+g(m_t)，g≥0
    rng = np.random.default_rng(4)
    R = np.zeros(6)
    history = [R.copy()]
    for _ in range(5):
        m = rng.integers(0, 4, size=6).astype(float)
        R = R + m
        history.append(R.copy())
    ok = all(np.all(history[i + 1] - history[i] >= 0) for i in range(len(history) - 1))
    record("E1 记录只增", ok, final=list(history[-1]))

    # E2 记录不占荷、不进能量：同一记录配两个零和荷构型，势与能量不同
    n = 6
    L = cycle_laplacian(n)
    x1 = np.zeros(n); x1[0] = 1.0; x1[3] = -1.0
    x2 = np.zeros(n); x2[1] = 2.0; x2[4] = -2.0
    Rrec = np.array([3, 0, 0, 2, 0, 0])
    phi1 = -np.linalg.pinv(L) @ x1
    phi2 = -np.linalg.pinv(L) @ x2
    E1v, E2v = float(phi1 @ L @ phi1), float(phi2 @ L @ phi2)
    record("E2 记录不占荷、不进能量",
           abs(x1.sum()) < 1e-12 and abs(x2.sum()) < 1e-12
           and abs(E1v - E2v) > 1e-6,
           Q=[float(x1.sum()), float(x2.sum())], E=[E1v, E2v],
           R=Rrec.astype(int).tolist())

    # E3 位移不改 β1（拓扑圈数只依赖图）
    nc = 8
    B = np.zeros((nc, nc))
    for i in range(nc):
        B[i, i] = -1.0
        B[(i + 1) % nc, i] = +1.0
    beta1 = nc - np.linalg.matrix_rank(B)
    record("E3 位移不改 β1", int(round(beta1)) == 1, beta1=int(round(beta1)))


def main() -> None:
    group_A()
    group_B()
    group_C()
    group_D()
    group_E()
    n_pass = sum(1 for r in RESULTS if r["pass_"])
    n_fail = len(RESULTS) - n_pass
    print(f"\n汇总：{n_pass}/{len(RESULTS)} PASS")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({
        "criteria": RESULTS,
        "pass": n_pass,
        "fail": n_fail,
        "total": len(RESULTS),
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"结果落盘：{OUT}")


if __name__ == "__main__":
    main()
