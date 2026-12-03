#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb105 · 量子力学的因果网络：反链上的 Born、链上的通道、类空对的交换。

四组判据：
  Q1 类空交换   反链上的两个局域算子对易（Zb028 定理 3.1）。
  Q2 无信号     一侧的幺正操作不改变另一侧的约化态（Zb021 定理 2.2）。
  Q3 反链 Born  反链上的 Born 权重非负、归一（Zb018 定理 2.2）。
  Q4 链通道     链上的 CPTP 映射保迹、Choi 矩阵半正定（Stinespring/CPTP）。

运行：python3 ZeroGPU/src/zb105_causal_network_qm.py
输出：ZeroGPU/results/zb105_causal_network_qm.json
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb105_causal_network_qm.json"
rng = np.random.default_rng(20261123)

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)


def rand_herm():
    A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    return (A + A.conj().T) / 2


def rand_unitary():
    A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    Q, R = np.linalg.qr(A)
    return Q @ np.diag(R.diagonal() / np.abs(R.diagonal()))


def partial_trace_A(rho):
    """2×2 复合态对 A 求偏迹，返回 B 的 2×2 约化态。"""
    rho = rho.reshape(2, 2, 2, 2)
    return np.einsum("aiaj->ij", rho)


def check_q1():
    XA = rand_herm()
    YB = rand_herm()
    comm = np.kron(XA, I2) @ np.kron(I2, YB) - np.kron(I2, YB) @ np.kron(XA, I2)
    return {"commutator_norm": float(np.linalg.norm(comm)), "commutes": bool(np.linalg.norm(comm) < 1e-10)}


def check_q2():
    # Bell 态
    psi = (np.kron([1, 0], [1, 0]) + np.kron([0, 1], [0, 1])) / np.sqrt(2)
    rho = np.outer(psi, psi.conj())
    U = rand_unitary()
    rho2 = np.kron(U, I2) @ rho @ np.kron(U.conj().T, I2)
    b1 = partial_trace_A(rho)
    b2 = partial_trace_A(rho2)
    diff = b1 - b2
    td = 0.5 * np.sum(np.abs(np.linalg.eigvalsh(diff)))
    return {"trace_distance_B": float(td), "no_signaling": bool(td < 1e-10)}


def check_q3():
    psi = (np.kron([1, 0], [1, 0]) + np.kron([0, 1], [0, 1])) / np.sqrt(2)
    rho = np.outer(psi, psi.conj())
    P0 = np.kron(np.array([[1, 0], [0, 0]], dtype=complex), I2)
    P1 = np.kron(np.array([[0, 0], [0, 1]], dtype=complex), I2)
    p0 = float(np.real(np.trace(rho @ P0)))
    p1 = float(np.real(np.trace(rho @ P1)))
    return {"p0": p0, "p1": p1, "sum": p0 + p1, "nonnegative": bool(p0 >= 0 and p1 >= 0),
            "born_ok": bool(abs(p0 + p1 - 1) < 1e-10)}


def depolarizing_choi(p=0.2):
    Ks = [np.sqrt(1 - p) * I2, np.sqrt(p / 3) * X, np.sqrt(p / 3) * Y, np.sqrt(p / 3) * Z]
    # |Omega> = |00> + |11>; J = sum_K (I ⊗ K) |Omega><Omega| (I ⊗ K)^†
    Omega = np.array([1, 0, 0, 1], dtype=complex).reshape(4, 1)
    J0 = Omega @ Omega.conj().T
    J = np.zeros((4, 4), dtype=complex)
    for K in Ks:
        M = np.kron(I2, K)
        J += M @ J0 @ M.conj().T
    return J, Ks


def check_q4():
    J, Ks = depolarizing_choi(0.2)
    # 保迹：sum K^† K = I
    tp = sum(K.conj().T @ K for K in Ks)
    eigs = np.linalg.eigvalsh((J + J.conj().T) / 2)
    return {
        "trace_preserving_error": float(np.linalg.norm(tp - I2)),
        "choi_min_eigenvalue": float(eigs.min()),
        "cp": bool(eigs.min() >= -1e-10),
        "tp": bool(np.linalg.norm(tp - I2) < 1e-10),
    }


def main():
    res = {
        "Q1_spacelike_commutator": check_q1(),
        "Q2_no_signaling": check_q2(),
        "Q3_antichain_born": check_q3(),
        "Q4_chain_channel": check_q4(),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(res, ensure_ascii=False, indent=2))
    print(f"\n写入 {OUT}")


if __name__ == "__main__":
    main()
