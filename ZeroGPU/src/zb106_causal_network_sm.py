#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb106 · 标准模型的因果网络：纤维、联络与回路的规范不变性。

四组判据：
  G1 U(1) 和乐   面相位在顶点规范变换下不变（Zb029 命题 1.5／定理 1.6）。
  G2 SU(2) 迹    非阿贝尔和乐的迹在规范变换下不变（Zb029 定理 1.8）。
  G3 立方 Bianchi 闭曲面的六个面通量之和为零（离散 Bianchi 恒等式）。
  G4 Wilson 回路  规范变换后 Wilson 回路的读数不变。

运行：python3 ZeroGPU/src/zb106_causal_network_sm.py
输出：ZeroGPU/results/zb106_causal_network_sm.json
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "zb106_causal_network_sm.json"
rng = np.random.default_rng(20261123)


def rand_su2():
    A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    Q, R = np.linalg.qr(A)
    Q = Q @ np.diag(R.diagonal() / np.abs(R.diagonal()))
    det = np.linalg.det(Q)
    return Q / np.sqrt(det)


def check_g1():
    # 单个面：顶点 0,1,2,3 逆时针；边 01,12,23,30
    theta = rng.normal(size=4)
    alpha = rng.normal(size=4)
    # 正文约定 U_a -> g_f U_a g_e^{-1}：边 a->b 上 theta_ab -> theta_ab + alpha_b - alpha_a
    th2 = np.array([theta[0] + alpha[1] - alpha[0],
                    theta[1] + alpha[2] - alpha[1],
                    theta[2] + alpha[3] - alpha[2],
                    theta[3] + alpha[0] - alpha[3]])
    flux = theta.sum()
    flux2 = th2.sum()
    return {"flux": float(flux), "flux_after_gauge": float(flux2),
            "invariant": bool(abs(flux - flux2) < 1e-12)}


def check_g2():
    U = [rand_su2() for _ in range(4)]
    g = [rand_su2() for _ in range(4)]
    # 正文约定 U_a -> g_f U_a g_e^{-1}：边 a->b 上 U_ab -> g_b U_ab g_a^†
    U2 = [g[1] @ U[0] @ g[0].conj().T,
          g[2] @ U[1] @ g[1].conj().T,
          g[3] @ U[2] @ g[2].conj().T,
          g[0] @ U[3] @ g[3].conj().T]
    # 闭环 0->1->2->3->0 的 holonomy 按路径顺序为 U3 U2 U1 U0
    W = np.trace(U[3] @ U[2] @ U[1] @ U[0])
    W2 = np.trace(U2[3] @ U2[2] @ U2[1] @ U2[0])
    return {"wilson": [float(W.real), float(W.imag)],
            "wilson_after_gauge": [float(W2.real), float(W2.imag)],
            "invariant": bool(abs(W - W2) < 1e-10)}


FACES = [
    [(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)],  # z=0
    [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)],  # z=1
    [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)],  # y=0
    [(0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)],  # y=1
    [(0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)],  # x=0
    [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)],  # x=1
]


def edge_key(a, b):
    return (a, b) if a < b else (b, a)


def sign(a, b):
    return 1 if a < b else -1


def check_g3():
    edges = {}
    for f in FACES:
        for k in range(4):
            a, b = f[k], f[(k + 1) % 4]
            edges.setdefault(edge_key(a, b), rng.normal())
    total = 0.0
    per_edge = {}
    for f in FACES:
        for k in range(4):
            a, b = f[k], f[(k + 1) % 4]
            e = edge_key(a, b)
            total += sign(a, b) * edges[e]
            per_edge[e] = per_edge.get(e, 0) + sign(a, b)
    return {"face_count": len(FACES), "edge_count": len(edges),
            "sum_face_flux": float(total),
            "each_edge_cancels": bool(all(v == 0 for v in per_edge.values())),
            "bianchi_zero": bool(abs(total) < 1e-12)}


def check_g4():
    # 用 G2 的 Wilson 回路；规范变换不改变 trace
    return check_g2()


def main():
    res = {
        "G1_u1_holonomy": check_g1(),
        "G2_su2_trace": check_g2(),
        "G3_cube_bianchi": check_g3(),
        "G4_wilson_loop": check_g4(),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(res, ensure_ascii=False, indent=2))
    print(f"\n写入 {OUT}")


if __name__ == "__main__":
    main()
