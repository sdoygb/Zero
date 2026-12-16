#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""meff_recheck.py — 独立重实现：一维 C–W slab 的逐模 lambda 与 M_eff。

不 import interface_lambda；按 build() 同样的物理（C 层 8、W 层 8、K=1、
界面 kappa=3、质量 12/184、每方向独立的 3 个偏振）重建 16x16 动力学矩阵，
算 (dU)^2/omega^2 的逐模贡献与 M_eff = sum/max。

对照：库内 interface_lambda.modes() 的 lambda_total=0.6420、n_modes_gt_600K=6。
"""
import math, json, os
import numpy as np

NC, NW = 8, 8
mC, mW = 12.0, 184.0
kappa = 3.0
N = NC + NW
m = np.array([mC] * NC + [mW] * NW)
K = np.zeros((N, N))
for i in range(N - 1):
    k = 1.0 if (i < NC - 1 or i >= NC) else kappa  # C-C=1, W-W=1, C-W=kappa
    K[i, i] += k; K[i + 1, i + 1] += k
    K[i, i + 1] -= k; K[i + 1, i] -= k
D = K / np.sqrt(np.outer(m, m))          # 质量加权动力学矩阵（16x16，每偏振）
w2, v = np.linalg.eigh(D)
w2 = np.clip(w2, 0, None)
# 库内频率标度：omega_C=1336*sqrt(12/mA)=1336 K；wK=omega_C*sqrt(w2/(4/mA))
omega_C = 1336.0 * math.sqrt(12.0 / mC)
wK = omega_C * np.sqrt(w2 / (4.0 / mC))
KB = 8.617333e-5
DI, R0 = 8.86, 2.07e-10
HBAR = 1.054571817e-34; EVJ = 1.602176634e-19; AMU = 1.66053907e-27
iC, iM = NC - 1, NC
lam = []
for k in range(N):
    if wK[k] <= 1e-6:
        lam.append(0.0); continue
    om = wK[k] * KB
    u0 = HBAR / math.sqrt(2.0 * om * EVJ)
    uC = v[iC, k] / math.sqrt(mC * AMU)
    uM = v[iM, k] / math.sqrt(mW * AMU)
    dR = (uM - uC) * u0
    g = DI / R0 * dR
    lam.append(2.0 * g * g / om)
lam = np.array(lam)
tot = lam.sum()
print("n_modes=%d  lambda_total=%.4f  (library 0.6420)" % (N, tot))
print("M_eff=sum/max=%.2f" % (tot / lam.max()))
o = np.argsort(-lam)
print("mode  wK(K)   lam_i   share")
for k in o[:8]:
    print("%3d %8.1f %7.4f %5.1f%%" % (k, wK[k], lam[k], 100 * lam[k] / tot))
for thr in (0.05, 0.10, 0.20):
    print("share>%2d%%: %d modes" % (100 * thr, int((lam / tot > thr).sum())))
json.dump({"lambda_total": tot, "M_eff": tot / lam.max(),
           "modes": [{"wK": float(wK[k]), "lam": float(lam[k])} for k in o]},
          open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "meff_recheck.json"), "w"), indent=1)
