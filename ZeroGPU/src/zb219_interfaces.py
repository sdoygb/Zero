#!/usr/bin/env python3
"""Zb219 · 三处跨层接口的现状核验（判定篇）。

FAIL ＝ 本篇要报告的一条判定，不是工具错误。
判据组：
  A1 尺度比 a_B/a（FCI 接口缺的那一格的量）
  A2 Slater F^0(2p) 的闭式复现（Zc044 的数值）
  A3 K4 的舞台谱（Zb005 的 Laplacian 谱）
  B1 三处接口的档位（文字，不判 PASS）
"""
import itertools
import json
import math

import numpy as np
import sympy as sp

out = {}

# ---- A1 尺度比：a_B / a（FCI 接口缺的「原子尺度 vs 格距」） ----
A_FM = 273.337          # Zb103 §1 的格距标定（fm）
A_B_FM = 52917.721      # 玻尔半径（fm）
ratio = A_B_FM / A_FM
out["A1"] = {
    "a_fm": A_FM,
    "a_B_fm": A_B_FM,
    "a_B_over_a": ratio,
    "target": 193.6,
    "pass": abs(ratio - 193.6) < 0.5,
}

# ---- A2 Slater F^0(2p)：氢基 Z=1 的闭式（93/512） ----
r1, r2 = sp.symbols("r1 r2", positive=True)
R21 = lambda r: r * sp.exp(-r / 2) / sp.sqrt(24)   # 氢 2p 径向，a0=1
dens = lambda r: R21(r) ** 2 * r ** 2
inner = sp.integrate(dens(r2), (r2, 0, r1))
F0 = sp.simplify(2 * sp.integrate(dens(r1) / r1 * inner, (r1, 0, sp.oo)))
F0v = float(F0.evalf())
target = 93 / 512
out["A2"] = {
    "F0_2p": F0v,
    "closed_form_93_512": target,
    "zc044_value": 0.181673,
    "diff_vs_zc044": 0.181673 - target,
    "pass": abs(F0v - target) < 1e-12,
}

# ---- A3 K4 的舞台谱：L = 4I − J，本征值 {0,4,4,4} ----
A = np.ones((4, 4)) - np.eye(4)
L = np.diag(A.sum(1)) - A
ev = sorted(round(float(x), 9) for x in np.linalg.eigvalsh(L))
out["A3"] = {"K4_lambda": ev, "pass": ev == [0.0, 4.0, 4.0, 4.0]}

# ---- A4 第一格：Q(L) = 边的方向二阶矩（连续化系数）----
# Q^{ij} = (1/2) Σ_e K_e ê^i ê^j。方格与正四面体给各向同性；长方（y 导纳减半）不给。
def dirs_square():
    ds = []
    for ax in range(3):
        for s in (1, -1):
            e = np.zeros(3)
            e[ax] = s
            ds.append(e)
    return np.array(ds)


def dirs_tetra():
    verts = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    ds = []
    for i in range(4):
        for j in range(i + 1, 4):
            e = verts[j] - verts[i]
            ds.append(e / np.linalg.norm(e))
    return np.array(ds)


Q_sq = dirs_square().T @ dirs_square()
Q_te = dirs_tetra().T @ dirs_tetra()
Q_an = np.diag([2.0, 1.0, 2.0])          # 长方环面：y 导纳是 x、z 的一半
iso = lambda Q: bool(np.allclose(Q - np.trace(Q) / 3 * np.eye(3), 0, atol=1e-9))
out["A4"] = {
    "Q_square": Q_sq.tolist(),
    "Q_tetra": Q_te.tolist(),
    "square_iso": iso(Q_sq),
    "tetra_iso": iso(Q_te),
    "aniso_iso": iso(Q_an),
    "pass": bool(iso(Q_sq) and iso(Q_te) and not iso(Q_an)),
}

# ---- A5 第二格：a_B = ξ/α（ξ 从 Zb157 的尺寸，α 从 Zb036；a 同锚）----
xi_fm = 386.16                  # Zb157 定理 4.1：ξ = ℏ/(m_e c)
alpha = 1.0 / 137.036
aB = xi_fm / alpha
out["A5"] = {
    "xi_fm": xi_fm,
    "alpha": alpha,
    "a_B_fm": aB,
    "a_B_over_a": aB / A_FM,
    "pass": abs(aB / A_FM - 193.5988) < 0.01,
}

# ---- B1 三处接口的档位（文字） ----
out["B1"] = {
    "GR": "第一格 Q(L) 已写：Q=(1/2)Σ K_e êê^T；方格/正四面体各向同性、长方非各向同性（A4）",
    "FCI": "第二格已写：a_B=ξ/α（A5）；Z 是核的输入（边界）",
    "SC": "Zb128 已接：舞台谱→N(0)、键深→ω_log、形变势→λ（三件位置齐）",
}

ok = all(out[k]["pass"] for k in ["A1", "A2", "A3"])
print(json.dumps(out, ensure_ascii=False, indent=1, default=str))
print("PASS" if ok else "FAIL")
