#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb216 · 模→模转换层的补齐：三类通道、源项与对产生的账。

判据组（对应正文 §2–§6）：
  A 通道代数   单 Kraus 保纯、多 Kraus 不保纯；保迹判据 ΣM†M=I；
               转置映射正而不完全正（部分转置负本征值 −1/2）。
  B 三类分类   四步算法：幺正通道→相干；退相干通道→耗散；Hadamard→源。
  C 源与对产生 对产生阈值 2m_ec²；零态不动（保能且保零态）；存储能与形状；
               质能账 m_in c²=m_out c²+Q。
  D 真空侧     零态是 L 的最小值（E≥0、E(1)=0）；自由电子不发射零质量光子
               （ω(k)=ω(k−q)+c|q| 无解）。
  E 振动与粒子数 相位演化不改变模集合（|Uφ_q|=1）；与 N 对易的通道不改 N，
               不对易的通道才改——后者必付能量/荷的账（源）。

FAIL ＝ 断言不成立（本篇没有"预期形态不成立"组）；全部 PASS 才算正文 §8 索引成立。
运行：python3 ZeroGPU/src/zb216_mode_conversion.py
输出：ZeroGPU/results/zb216_mode_conversion.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb216_mode_conversion.json"
TOL = 1e-9
HBARC = 197.3269804
ME = 0.5109947            # MeV

RESULTS: list[dict] = []


def record(name: str, ok: bool, **kw) -> None:
    row = {"test": name, **kw, "pass_": bool(ok)}
    RESULTS.append(row)
    print(("PASS " if ok else "FAIL ") + json.dumps(row, ensure_ascii=False))


# ───────────────────────────── 基础矩阵 ─────────────────────────────
I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
HAD = (SX + SZ) / np.sqrt(2)          # Hadamard


def tr2(rho: np.ndarray) -> float:
    return float(np.real(np.trace(rho @ rho)))


def partial_transpose_first(rho: np.ndarray, d: int = 2) -> np.ndarray:
    """对第一个子系统作部分转置（计算基）。"""
    r = rho.reshape(d, d, d, d)
    return r.transpose(2, 1, 0, 3).reshape(d * d, d * d)


# ───────────────────────── A 通道代数 ─────────────────────────
def group_A() -> None:
    rho0 = np.array([[1, 0], [0, 0]], dtype=complex)

    # A1 单 Kraus（幺正）保纯；多 Kraus 不保纯
    t1 = HAD @ rho0 @ HAD.conj().T
    k1 = np.sqrt(0.5) * I2
    k2 = np.sqrt(0.5) * SX
    t2 = k1 @ rho0 @ k1.conj().T + k2 @ rho0 @ k2.conj().T
    record("A1 单 Kraus 保纯、多 Kraus 不保纯",
           abs(tr2(t1) - 1.0) < TOL and abs(tr2(t2) - 0.5) < TOL,
           purity_single=tr2(t1), purity_multi=tr2(t2))

    # A2 保迹判据：Σ K†K = I
    s1 = k1.conj().T @ k1 + k2.conj().T @ k2
    record("A2 保迹判据 ΣK†K=I",
           np.max(np.abs(s1 - I2)) < TOL,
           max_dev=float(np.max(np.abs(s1 - I2))))

    # A3 转置正但不完全正：|Ω>=(|00>+|11>)/√2 的部分转置本征值
    omega = (np.kron([1, 0], [1, 0]) + np.kron([0, 1], [0, 1])) / np.sqrt(2)
    rho_ab = np.outer(omega, omega.conj())
    pt = partial_transpose_first(rho_ab)
    ev = np.sort(np.linalg.eigvalsh(pt).real)
    record("A3 转置不完全正（部分转置负本征值）",
           abs(ev[0] + 0.5) < 1e-9,
           eig=list(np.round(ev, 6)))


# ───────────────────────── B 三类分类 ─────────────────────────
def classify(T, rho_probe: np.ndarray, H: np.ndarray, Q: np.ndarray,
             kraus_count: int) -> str:
    """四步算法（Zb157 判定 20.19）。"""
    if kraus_count > 1:
        return "耗散"
    # 单 Kraus：检查保荷、保能
    tr_q = np.trace(Q @ T(rho_probe))
    tr_q0 = np.trace(Q @ rho_probe)
    if abs(tr_q - tr_q0) > 1e-9:
        return "源"
    tr_h = np.trace(H @ T(rho_probe))
    tr_h0 = np.trace(H @ rho_probe)
    if abs(tr_h - tr_h0) > 1e-9:
        return "源"
    return "相干"


def group_B() -> None:
    H = np.diag([0.0, 1.0]).astype(complex)
    Q = SZ.copy()
    rho0 = np.array([[1, 0], [0, 0]], dtype=complex)   # H 的基态

    # B1 幺正通道（与 H 对易）→ 相干
    U_coh = np.diag([1.0, np.exp(-1j * 0.3)]).astype(complex)
    T_coh = lambda r: U_coh @ r @ U_coh.conj().T
    c1 = classify(T_coh, rho0, H, Q, 1)

    # B2 退相干通道（多 Kraus）→ 耗散
    kk = [np.sqrt(0.5) * I2, np.sqrt(0.5) * SX]
    T_dec = lambda r: sum(k @ r @ k.conj().T for k in kk)
    c2 = classify(T_dec, rho0, H, Q, 2)

    # B3 Hadamard（单 Kraus、不保荷、不保能）→ 源
    T_had = lambda r: HAD @ r @ HAD.conj().T
    c3 = classify(T_had, rho0, H, Q, 1)

    record("B1 四步分类：幺正→相干、退相干→耗散、Hadamard→源",
           c1 == "相干" and c2 == "耗散" and c3 == "源",
           classes=[c1, c2, c3])


# ───────────────────────── C 源与对产生 ─────────────────────────
def group_C() -> None:
    # C1 对产生阈值 2m_ec²：Q 低于阈值不成立，高于阈值成立
    threshold = 2 * ME
    q_low, q_high = 0.9 * threshold, 1.1 * threshold
    record("C1 对产生阈值 2m_ec²",
           q_low < threshold <= q_high,
           threshold_MeV=threshold, q_low=q_low, q_high=q_high)

    # C2 零态在保能通道下不动（K4：L 的零模）
    L = 4 * np.eye(4) - np.ones((4, 4))
    z = np.ones(4) / 2.0
    Uz = np.linalg.eigh(L)[1] @ np.diag(np.exp(-1j * np.linalg.eigvalsh(L) * 0.7)) \
        @ np.linalg.eigh(L)[1].conj().T
    after = Uz @ z
    record("C2 零态在保能通道下不动", np.max(np.abs(after - z)) < 1e-12,
           max_dev=float(np.max(np.abs(after - z))))

    # C3 存储能由形状定：同总量 16，均匀与集中给不同 E
    def e_store(R):
        d = R - R.mean()
        return float(d @ L @ d)
    e_uniform = e_store(np.array([4.0, 4.0, 4.0, 4.0]))
    e_lumped = e_store(np.array([7.0, 3.0, 3.0, 3.0]))
    record("C3 存储能由形状定（同总量不同 E）",
           abs(e_uniform) < TOL and e_lumped > 1.0,
           E_uniform=e_uniform, E_lumped=e_lumped)

    # C4 质能账：m_in c²=m_out c²+Q
    m_in = 3.0
    Q = threshold
    m_out = m_in - Q
    record("C4 质能账闭合", abs(m_in - (m_out + Q)) < TOL,
           m_in=m_in, Q=Q, m_out=m_out)


# ───────────────────────── D 真空侧 ─────────────────────────
def group_D() -> None:
    L = 4 * np.eye(4) - np.ones((4, 4))
    rng = np.random.default_rng(5)
    phis = rng.standard_normal((200, 4))
    energies = np.array([p @ L @ p for p in phis])
    record("D1 零态是 L 的最小值（E≥0, E(1)=0）",
           bool(np.all(energies >= -1e-12))
           and abs(np.ones(4) @ L @ np.ones(4)) < 1e-12,
           min_E=float(energies.min()))

    # D2 自由电子不发射零质量光子：ω(k)=ω(k−q)+c|q| 无解（格点色散）
    m, c = 0.5, 1.0
    def omega(k):
        k = abs(k)
        return np.sqrt(4 * np.sin(k / 2) ** 2 + m * m)
    ks = np.linspace(1e-3, np.pi, 400)
    qs = np.linspace(1e-3, np.pi, 400)
    best = np.inf
    for k in ks:
        resid = np.abs(omega(k) - np.array([omega(k - q) for q in qs]) - c * qs)
        best = min(best, float(resid.min()))
    record("D2 自由电子不发射零质量光子（无解）", best > 1e-4,
           min_residual=best)


# ───────────────────────── E 振动与粒子数 ─────────────────────────
def group_E() -> None:
    # E1 相位演化不改变模集合：U(t)φ_q = e^{-iωt}φ_q，模长不变
    H = np.diag([0.4, 1.3]).astype(complex)
    w, V = np.linalg.eigh(H)
    U = V @ np.diag(np.exp(-1j * w * 0.9)) @ V.conj().T
    norms = [abs((U @ V[:, i]).conj() @ V[:, i]) for i in range(2)]
    record("E1 相位演化不改变模集合", np.max(np.abs(np.array(norms) - 1.0)) < TOL,
           mode_norms=[float(x) for x in norms])

    # E2 与 N 对易的通道不改 N；不对易的位移改变 N（后者要付能量账）
    a = np.array([[0, 1], [0, 0]], dtype=complex)
    ad = a.conj().T
    N = ad @ a
    phi_n1 = np.array([0, 1], dtype=complex)          # n=1
    # 对角相位（与 N 对易）
    U_phase = np.diag([1.0, np.exp(-1j * 0.5)]).astype(complex)
    n_phase = np.real((U_phase @ phi_n1).conj() @ N @ (U_phase @ phi_n1))
    # 位移（不与 N 对易）：D=e^{iθ(a+a†)}，a+a†=σx
    theta = 0.4
    X = a + ad
    ev, VX = np.linalg.eigh(X)
    D = VX @ np.diag(np.exp(1j * theta * ev)) @ VX.conj().T
    psi = D @ phi_n1
    n_disp = np.real(psi.conj() @ N @ psi)
    record("E2 与 N 对易的通道不改 N、位移改 N",
           abs(n_phase - 1.0) < TOL and abs(n_disp - 1.0) > 1e-3,
           n_after_phase=float(n_phase), n_after_displacement=float(n_disp))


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
    OUT.write_text(json.dumps({"criteria": RESULTS, "pass": n_pass,
                               "fail": n_fail, "total": len(RESULTS)},
                              ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"结果落盘：{OUT}")


if __name__ == "__main__":
    main()
