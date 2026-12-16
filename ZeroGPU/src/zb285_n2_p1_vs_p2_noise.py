#!/usr/bin/env python3
"""Zb285：N=2 上 p=1 与 p=2 的噪声+有限采样成功率对照。"""
import json, sys, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb285_n2_p1_vs_p2_noise.json'

def max_pg(N, edges, p, trials=50):
    C = cost_vec(N, edges); psi0 = np.ones(1 << N, complex) / SQ(1 << N)
    mask = (C == -len(edges))
    def neg(x):
        s = state(psi0, x[:p], x[p:], N, C)
        return -float(np.sum(np.abs(s[mask]) ** 2))
    rng = np.random.default_rng(0); best = 0.0
    for _ in range(trials):
        r = minimize(neg, rng.uniform(0, 2 * np.pi, 2 * p), method='BFGS',
                     options={'maxiter': 300, 'gtol': 1e-10})
        best = max(best, -float(r.fun))
    return best, C

def main():
    N = 2; edges = [(0, 1)]
    pg1, _ = max_pg(N, edges, 1); pg2, _ = max_pg(N, edges, 2)
    rows = []
    for q in [1.0, 0.9, 0.7, 0.5, 0.0]:
        P1 = q * pg1 + (1 - q) * 0.5
        P2 = q ** 2 * pg2 + (1 - q ** 2) * 0.5
        shots = {str(M): dict(p1=1 - (1 - P1) ** M, p2=1 - (1 - P2) ** M)
                 for M in [1, 2, 5, 10]}
        rows.append(dict(q=q, p1_single=P1, p2_single=P2, diff_p1_minus_p2=P1 - P2,
                         shots=shots))
        print(rows[-1], flush=True)
    ok = (abs(pg1 - 1) < 1e-8 and abs(pg2 - 1) < 1e-8 and
          all(r['diff_p1_minus_p2'] > -1e-12 for r in rows) and
          all(r['diff_p1_minus_p2'] > 0 for r in rows if 0 < r['q'] < 1))
    json.dump(dict(pg1=pg1, pg2=pg2, rows=rows, ok=ok), open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
