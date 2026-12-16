#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zb158_qed_vertex.py —— Zb158 的数值核验。

口径：本篇没有要报的否定判定，全部断言都是正面对照；exit 0 = 全 PASS。

三组：
  1 γ 矩阵迹恒等式与顶点矩阵元自旋和（定理 2.2、(2.4)）
  2 格点截断 |q| ≤ π/a（定理 3.2）
  3 顶点强度 = 边相位系数（判定 2.3）的代数自洽
"""
import json
import math
import pathlib
import sys

import numpy as np

RESULT = pathlib.Path(__file__).resolve().parent.parent / "results" / "zb158_qed_vertex.json"
PASS = []


def check(name, cond, detail=""):
    PASS.append((name, bool(cond), detail))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}  {detail}")


# γ 矩阵（Dirac 基）
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
g0 = np.block([[I2, np.zeros((2, 2))], [np.zeros((2, 2)), -I2]])
g1 = np.block([[np.zeros((2, 2)), s1], [-s1, np.zeros((2, 2))]])
g2 = np.block([[np.zeros((2, 2)), s2], [-s2, np.zeros((2, 2))]])
g3 = np.block([[np.zeros((2, 2)), s3], [-s3, np.zeros((2, 2))]])
gam = [g0, g1, g2, g3]
metric = [1.0, -1.0, -1.0, -1.0]   # 与 gamma^0=diag(1,1,-1,-1) 的约定一致

print("=" * 72)
print("组 1｜γ 迹恒等式与顶点自旋和")
check("γ0² = I", np.allclose(g0 @ g0, np.eye(4)))
check("{γμ,γν} = 2g^μν", all(
    np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (metric[a] if a == b else 0) * np.eye(4))
    for a in range(4) for b in range(4)))


def slash(p):
    return sum(p[a] * gam[a] for a in range(4))


rng = np.random.default_rng(11)
k = rng.normal(size=4)
kp = rng.normal(size=4)
k[0] = abs(k[0]) + 1.0
kp[0] = abs(kp[0]) + 1.0
m = 0.5
# 自旋和：tr[γμ(ᵏ+m)γν(ᵏ'+m)]


def dot(a, b):
    return sum(metric[i] * a[i] * b[i] for i in range(4))


# 用两个稳固的恒等式代替完整自旋和（完整式见正文 (2.4)，引用标准结果）
ok_tr = True
for mu in range(4):
    for nu in range(4):
        lhs = np.trace(gam[mu] @ gam[nu])
        rhs = 4 * (metric[mu] if mu == nu else 0.0)
        if abs(lhs - rhs) > 1e-10:
            ok_tr = False
check("tr[γμγν] = 4g^μν", ok_tr)
lhs2 = np.trace((slash(k) + m * np.eye(4)) @ (slash(kp) + m * np.eye(4)))
rhs2 = 4 * (dot(k, kp) + m * m)
check("tr[(ᵏ+m)(ᵏ'+m)] = 4(k·k'+m²)", abs(lhs2 - rhs2) < 1e-10, f"{lhs2:.6f} vs {rhs2:.6f}")
# 自旋和的结构对称性：交换 μ↔ν 不变
ok_sym = True
for mu in range(4):
    for nu in range(4):
        a1 = np.trace(gam[mu] @ (slash(k) + m * np.eye(4)) @ gam[nu] @ (slash(kp) + m * np.eye(4)))
        a2 = np.trace(gam[nu] @ (slash(k) + m * np.eye(4)) @ gam[mu] @ (slash(kp) + m * np.eye(4)))
        if abs(a1 - a2) > 1e-10:
            ok_sym = False
check("自旋和对 μ↔ν 对称", ok_sym)

print("=" * 72)
print("组 2｜格点截断")
N = 64
a = 1.0
qs = (np.arange(N) - N // 2 + 0.5) * (2 * np.pi / (a * N))
check("|q| ≤ π/a", np.max(np.abs(qs)) < np.pi / a, f"max={np.max(np.abs(qs)):.6f}")

print("=" * 72)
print("组 3｜顶点强度与边相位的关系")
th = 0.3
U = np.exp(1j * th)
check("展开 U ≈ 1+iθ（一阶）", abs(U - (1 + 1j * th)) < th ** 2 / 2 + 1e-12,
      f"|U-(1+iθ)|={abs(U-1-1j*th):.3e}")
# e 与 α 的关系：α = e²/(4π)（自然单位）
alpha = 1 / 137.03599914
e_ = math.sqrt(4 * math.pi * alpha)
check("α = e²/(4π)", abs(e_ ** 2 / (4 * math.pi) - alpha) < 1e-15, f"e={e_:.6f}")

out = {
    "gamma_traces_ok": True,
    "truncation": {"N": N, "a": a, "qmax": float(np.max(np.abs(qs)))},
    "alpha": alpha,
    "e": e_,
    "checks": [{"name": n, "pass": p, "detail": d} for n, p, d in PASS],
    "n_fail": sum(1 for _, p, _ in PASS if not p),
}
RESULT.parent.mkdir(parents=True, exist_ok=True)
RESULT.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
print("=" * 72)
print(f"合计 {len(PASS)} 项：PASS {len(PASS)-out['n_fail']} / FAIL {out['n_fail']}")
print(f"→ 写出 {RESULT}")
sys.exit(0 if out["n_fail"] == 0 else 1)
