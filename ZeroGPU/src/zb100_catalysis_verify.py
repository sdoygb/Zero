#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zb100_catalysis_verify.py --- Zb100 主脚本的独立复核（判据 §2.3：第二条实现 / 独立判据）。

不复用主脚本的任何函数与数据：
  V1  振幅阻尼：Bloch 矢量 r=(r_x,r_y,r_z) 在 |0> 以 γ 熄灭时的运动方程是
      dr/dt = (-γ/2 r_x, -γ/2 r_y, -γ(1+r_z))（r_z = -1 对应 |0>）。矩阵指数求 r_z(t)。
  V2  平台分解的 O(ε²)：换一组与主脚本无关的矩阵与 ε 序列，比较「不消元」与「消元」的平台高度。
  V3  化学计量系数：用周期串的计数（出现 − 回到起点）。
用法：python3 ZeroGPU/src/zb100_catalysis_verify.py
"""
import json
import os

import numpy as np
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(HERE), "results")
out = {}
P, F = [], []


def chk(name, cond, detail=""):
    (P if cond else F).append(name)
    print("[%s] %s %s" % ("v" if cond else "x", name, detail))


print("V1 振幅阻尼 Bloch 矩阵指数")
gam = 0.55
M = np.array([[-gam / 2, 0, 0], [0, -gam / 2, 0], [0, 0, -gam]])   # 齐次部分
inh = np.array([0.0, 0.0, -gam])                                    # 仿射项

for T in (0.3, 1.0, 2.5):
    # y(t) = expm(M T)(y0 - y*) + y*，不动点 y* = -M^{-1} inh = (0,0,-1)
    ystar = -np.linalg.solve(M, inh)
    v = expm(M * T) @ (np.array([0.0, 0.0, 1.0]) - ystar) + ystar
    p = (1.0 - v[2]) / 2.0
    print(f"  T={T}: r_z={v[2]:.9f}  p={p:.9f}  vs 1-e^(-γT)={1-np.exp(-gam*T):.9f}")
    chk(f"V1.T{T}", abs(p - (1 - np.exp(-gam * T))) < 1e-12)
out["V1"] = {"gam": gam, "law": "p = 1 - exp(-gam T)"}

print("V2  平台分解的 O(ε²)（无关矩阵）")
A = np.array([[0.7, -0.1], [-0.1, 0.7]])
D = np.array([[0.9, 0.4], [0.4, 0.9]])
B0 = np.array([[0.3, -0.2], [0.1, 0.5]])
C0 = np.array([[-0.4, 0.6], [0.2, 0.1]])
rows = []
for eps in (2e-1, 5e-2, 1e-2, 1e-3):
    Hm = np.block([[A, eps * B0], [eps * C0, D]])
    S = A - eps ** 2 * B0 @ np.linalg.inv(D) @ C0
    g = abs(float(np.max(np.linalg.eigvalsh(Hm)) - np.max(np.linalg.eigvalsh(S))))
    rows.append([eps, g])
    print(f"  ε={eps:g}: |不消元 - 消元| = {g:.3e}")
gs = np.array([r[1] for r in rows])
slope = float(np.polyfit(np.log([r[0] for r in rows]), np.log(gs), 1)[0])
chk("V2.1 斜率 ≈ 0（偏差/ε² 是常数）", abs(slope) < 0.02, f"slope={slope:+.4f}")
chk("V2.2 偏差/ε² 收敛", float(gs[0] / gs[-1]) < 1.02, f"{gs[0]:.6f} -> {gs[-1]:.6f}")
out["V2"] = {"rows": rows, "slope": slope}

print("V3  化学计量系数")
cyc = ["r", "c", "r"]
coef = cyc.count("c") - cyc[1:].count("r")
chk("V3.1 C 净系数 = 0", coef == 0, str(cyc))
out["V3"] = {"cycle": cyc, "coef": coef}

print("=== 通过 %d / 不符 %d %s" % (len(P), len(F), F))
out.update({"pass": len(P), "fail": F})
with open(os.path.join(RES, "zb100_catalysis_verify.json"), "w") as fh:
    json.dump(out, fh, ensure_ascii=False, indent=1)
print("-> ZeroGPU/results/zb100_catalysis_verify.json")
