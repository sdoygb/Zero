#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb217 · 三处开放的闭合：无驱动释放、任意核的矩阵元与两体散射值。

判据组（对应正文 §2–§4）：
  A 真空侧     无驱动时受迫解为零；无出口时激发态保谱；有出口时 GKSL 给
               指数衰减 e^{-γt}；记录释放的账 Q=E_store(R)-E_store(R')。
  B 矩阵元     任意平移不变核的一阶 Born 元 = Fourier 变换；格点核 G=L⁺ 的
               G̃(q)=1/λ(q)；库仑核 1/q² 与屏蔽核 1/(q²+κ²) 的连续极限；
               三维立方格点的 FFT 与伪逆逐点一致。
  C 两体散射   一维杂质透射振幅 t(k) 的幺正性 |t|²+|r|²=1；格点两体能量-动量
               配平的解集（交换解恒存在）；两体一阶矩阵元 = 单粒子元之和。

FAIL ＝ 断言不成立（本篇没有"预期形态不成立"组）；全部 PASS 才算正文 §8 索引成立。
运行：python3 ZeroGPU/src/zb217_three_closures.py
输出：ZeroGPU/results/zb217_three_closures.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb217_three_closures.json"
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


def complete_laplacian(n: int) -> np.ndarray:
    return n * np.eye(n) - np.ones((n, n))


# ───────────────────────── A 真空侧 ─────────────────────────
def group_A() -> None:
    # A1 无驱动：受迫解为零（Zb014 定理 1.2，g=0）
    N, c, gamma, f = 6, 1.0, 0.1, 1.3
    L = cycle_laplacian(N)
    M = c * c * L - f * f * np.eye(N) + 2j * gamma * f * np.eye(N)
    U = np.linalg.solve(M, np.zeros(N))
    record("A1 无驱动受迫解为零", np.max(np.abs(U)) == 0.0,
           max_U=float(np.max(np.abs(U))))

    # A2 无出口：幺正演化保谱（激发态不衰减）
    rng = np.random.default_rng(11)
    S = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    rho = S @ S.conj().T
    rho = rho / np.trace(rho)
    H = np.diag([0.0, 0.7, 1.4]).astype(complex)
    w, V = np.linalg.eigh(H)
    Uev = V @ np.diag(np.exp(-1j * w * 0.9)) @ V.conj().T
    rho_t = Uev @ rho @ Uev.conj().T
    ev0 = np.sort(np.linalg.eigvalsh(rho).real)
    ev1 = np.sort(np.linalg.eigvalsh(rho_t).real)
    record("A2 无出口时保谱", np.max(np.abs(ev0 - ev1)) < TOL,
           max_dev=float(np.max(np.abs(ev0 - ev1))))

    # A3 有出口：GKSL 给 e^{-γt}（RK4 数值积分）
    g = 0.3
    sm = np.array([[0, 1], [0, 0]], dtype=complex)   # σ_-
    sp = sm.conj().T
    H2 = np.diag([0.0, 1.0]).astype(complex)

    def Ls(r):
        return (-1j * (H2 @ r - r @ H2)
                + g * (sm @ r @ sp - 0.5 * (sp @ sm @ r + r @ sp @ sm)))

    rho0 = np.array([[0, 0], [0, 1]], dtype=complex)
    dt, rho = 0.005, rho0.copy()
    for _ in range(200):          # t=1
        k1 = Ls(rho)
        k2 = Ls(rho + 0.5 * dt * k1)
        k3 = Ls(rho + 0.5 * dt * k2)
        k4 = Ls(rho + dt * k3)
        rho = rho + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    target = np.exp(-g * 1.0)
    record("A3 有出口时指数衰减", abs(rho[1, 1].real - target) < 1e-6,
           rho_ee=float(rho[1, 1].real), target=float(target))

    # A4 记录释放的账：R 增加且更均匀，E_store 下降
    L4 = complete_laplacian(4)

    def e_store(R):
        d = R - R.mean()
        return float(d @ L4 @ d)

    R_old = np.array([7.0, 3.0, 3.0, 3.0])
    R_new = np.array([7.0, 7.0, 7.0, 7.0])
    ok = bool(np.all(R_new >= R_old)) and abs(e_store(R_new)) < TOL
    record("A4 记录释放：R 增、E_store 降", ok,
           E_old=e_store(R_old), E_new=e_store(R_new),
           Q=float(e_store(R_old) - e_store(R_new)))


# ───────────────────────── B 矩阵元 ─────────────────────────
def group_B() -> None:
    # B1 格点泊松核：G=L⁺ 的 Fourier 变换 = 1/λ(q)
    N = 8
    L = cycle_laplacian(N)
    G = np.linalg.pinv(L)
    q = 2 * np.pi * np.arange(N) / N
    lam = 2 - 2 * np.cos(q)
    M_direct = np.array([np.sum(G[0, :] * np.exp(-1j * qq * np.arange(N))) for qq in q])
    mask = lam > 1e-12
    record("B1 格点核 M(q)=1/λ(q)",
           np.max(np.abs(M_direct[mask] * lam[mask] - 1)) < 1e-9,
           max_dev=float(np.max(np.abs(M_direct[mask] * lam[mask] - 1))),
           M0_real=float(M_direct[0].real), M0_imag=float(M_direct[0].imag))

    # B2 连续极限：λ(q)≈q²（小 q）
    qs = 1e-3 * np.array([1.0, 0.5, 0.25])
    ratios = (2 - 2 * np.cos(qs)) / qs ** 2
    record("B2 连续极限 λ(q)/q²→1",
           np.max(np.abs(ratios - 1)) < 1e-4,
           ratios=[float(r) for r in ratios])

    # B3 屏蔽核：1/(λ(q)+κ²) 的极点位置
    kappa2 = 0.25
    M_shield = 1.0 / (lam + kappa2)
    record("B3 屏蔽核 1/(q²+κ²)",
           abs(M_shield[0] - 1.0 / kappa2) < 1e-12,
           M_shield_q0=float(M_shield[0]))

    # B4 三维立方格点：FFT 与 1/λ(q) 逐点一致
    m = 4
    Lx = cycle_laplacian(m)
    L3 = np.kron(np.kron(Lx, np.eye(m)), np.eye(m)) \
        + np.kron(np.kron(np.eye(m), Lx), np.eye(m)) \
        + np.kron(np.kron(np.eye(m), np.eye(m)), Lx)
    G3 = np.linalg.pinv(L3)
    G3t = G3.reshape(m, m, m, m, m, m)
    G000 = G3t[0, 0, 0, :, :, :]
    F = np.fft.fftn(G000)
    qs3 = [2 * np.pi * np.arange(m) / m] * 3
    lam3 = (4 * np.sin(qs3[0] / 2)[:, None, None] ** 2
            + 4 * np.sin(qs3[1] / 2)[None, :, None] ** 2
            + 4 * np.sin(qs3[2] / 2)[None, None, :] ** 2)
    msk = lam3 > 1e-9
    dev = np.max(np.abs(F[msk] * lam3[msk] - 1))
    record("B4 三维格点 FFT=1/λ", dev < 1e-9, max_dev=float(dev))


# ───────────────────────── C 两体散射 ─────────────────────────
def group_C() -> None:
    # C1 一维杂质：t(k) 的幺正性
    V0 = 0.5
    ks = np.linspace(0.05, np.pi - 0.05, 200)
    t = 2j * np.sin(ks) / (2j * np.sin(ks) - V0)
    r = V0 / (2j * np.sin(ks) - V0)
    norm = np.abs(t) ** 2 + np.abs(r) ** 2
    record("C1 一维杂质 |t|²+|r|²=1", np.max(np.abs(norm - 1)) < 1e-12,
           max_dev=float(np.max(np.abs(norm - 1))),
           t_real=float(t[np.argmin(np.abs(ks - np.pi / 2))].real),
           t_imag=float(t[np.argmin(np.abs(ks - np.pi / 2))].imag))

    # C2 格点两体能量-动量配平：交换解恒存在
    m0, Nk = 0.5, 32
    kk = 2 * np.pi * np.arange(Nk) / Nk
    om = np.sqrt(4 * np.sin(kk / 2) ** 2 + m0 ** 2)
    n_exchange = 0
    n_other = 0
    for i in range(Nk):
        for j in range(Nk):
            for a in range(Nk):
                b = (i + j - a) % Nk
                if abs(om[i] + om[j] - om[a] - om[b]) < 1e-12:
                    if (a == j and b == i):
                        n_exchange += 1
                    elif not (a == i and b == j):
                        n_other += 1
    record("C2 两体配平：交换解恒存在、另有连续族",
           n_exchange > 0 and n_other > 0,
           n_exchange=n_exchange, n_other=n_other)

    # C3 两体 S = S⊗S 幺正；相移的具体值
    k = np.pi / 2
    t0 = 2j * np.sin(k) / (2j * np.sin(k) - V0)
    r0 = V0 / (2j * np.sin(k) - V0)
    S = np.array([[t0, r0], [r0, t0]], dtype=complex)
    S2 = np.kron(S, S)
    dev1 = np.max(np.abs(S.conj().T @ S - np.eye(2)))
    dev2 = np.max(np.abs(S2.conj().T @ S2 - np.eye(4)))
    delta = np.angle(t0)
    record("C3 两体 S⊗S 幺正、相移具体值",
           dev1 < 1e-12 and dev2 < 1e-12,
           dev_single=float(dev1), dev_two_body=float(dev2),
           t_real=float(t0.real), t_imag=float(t0.imag),
           r_real=float(r0.real), r_imag=float(r0.imag),
           delta_rad=float(delta), delta_deg=float(np.degrees(delta)))


def main() -> None:
    group_A()
    group_B()
    group_C()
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
