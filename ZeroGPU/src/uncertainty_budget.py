#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""uncertainty_budget.py — 全不确定度预算：从 (mu, omega, D_I, N_B, M_eff, mu*) 到 T_c。

模型：lambda1 = 2 N_B g^2/omega, g=(D_I/R0)u0, u0=sqrt(hbar/(2 mu omega));
      lambda = M_eff lambda1; T_c = McMillan; 全谱修正 x[1,1.6]。
蒙特卡洛：参数按各自范围均匀/对数均匀抽样；输出 T_c 的 16/50/84 分位与 P(Tc>195)。
场景：A=数据偏向（mu=10, M=1.84）；B=库内原模型（mu=3.86, M=6）；C=全范围。
"""
import json, math, os
import numpy as np

R0 = 2.03e-10
HBAR = 1.054571817e-34; AMU = 1.66053907e-27; EVJ = 1.602176634e-19
KB_EV = 8.617333e-5

def lam1_of(mu, w_K, D_I, N_B):
    w_ev = w_K * KB_EV
    w_rad = w_ev * EVJ / HBAR
    u0 = math.sqrt(HBAR / (2 * mu * AMU * w_rad))
    g = (D_I / R0) * u0
    return 2 * N_B * g * g / w_ev

def tc_mcm(lam, w_K, mustar):
    den = lam - mustar * (1 + 0.62 * lam)
    if den <= 0:
        return 0.0
    return (w_K / 1.2) * math.exp(-1.04 * (1 + lam) / den)

def run(n, mu_rng, w_rng, M_choice, seed=42):
    rng = np.random.default_rng(seed)
    mu = 10 ** rng.uniform(math.log10(mu_rng[0]), math.log10(mu_rng[1]), n)
    w = 10 ** rng.uniform(math.log10(w_rng[0]), math.log10(w_rng[1]), n)
    D = 8.49 * (1 + 0.30 * rng.uniform(-1, 1, n))
    NB = 1.56 * (1 + 0.50 * rng.uniform(-1, 1, n))
    if isinstance(M_choice, tuple):
        M = rng.choice(list(M_choice[0]), p=M_choice[1], size=n)
    else:
        M = np.full(n, float(M_choice))
    ms = rng.uniform(0.096, 0.12, n)
    out = []
    for i in range(n):
        l1 = lam1_of(mu[i], w[i], D[i], NB[i])
        t = tc_mcm(M[i] * l1, w[i], ms[i]) * rng.uniform(1.0, 1.6)
        out.append(t)
    out = np.array(out)
    return dict(p16=float(np.percentile(out, 16)), p50=float(np.percentile(out, 50)),
                p84=float(np.percentile(out, 84)), p_gt195=float((out > 195).mean()),
                lam1_med=float(np.median([lam1_of(mu[i], w[i], D[i], NB[i]) for i in range(0, n, 50)])),
                n=n)

if __name__ == "__main__":
    A = run(20000, (10.0, 10.8), (2250, 2250), 1.84)
    B = run(20000, (3.86, 3.86), (2250, 2250), 6.0)
    C = run(20000, (3.86, 10.8), (822, 2250), ([1.84, 6.0], [0.5, 0.5]))
    print("A 数据偏向 (mu=10, M=1.84):", A)
    print("B 库内原模型 (mu=3.86, M=6):", B)
    print("C 全范围:", C)
    out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "uncertainty_budget.json")
    json.dump({"A": A, "B": B, "C": C}, open(out, "w"), ensure_ascii=False, indent=1)
    print("saved", out)
