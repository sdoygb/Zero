#!/usr/bin/env python3
"""Zb271：C4 上 p=1 的基态测量成功概率上界与能量最优值。"""
import json, sys, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb271_c4_p1_expressivity.json'

def main():
    N = 4; edges = [(0,1),(1,2),(2,3),(3,0)]; C = cost_vec(N, edges)
    psi0 = np.ones(1 << N, complex) / SQ(1 << N)
    mask = (C == -4)
    def Pg(x):
        s = state(psi0, [x[0]], [x[1]], N, C)
        return -float(np.sum(np.abs(s[mask]) ** 2))
    def Fe(x):
        s = state(psi0, [x[0]], [x[1]], N, C)
        return float(np.real(np.vdot(s, C * s)))
    best = (0.0, None); fbest = (1e9, None)
    starts = []
    for b in np.linspace(0, 2 * np.pi, 17)[:-1]:
        for g in np.linspace(0, 2 * np.pi, 17)[:-1]:
            starts.append([b, g])
    for x0 in starts:
        r = minimize(Pg, x0, method='BFGS', options={'gtol': 1e-10, 'maxiter': 200})
        if -r.fun > best[0]: best = (-r.fun, r.x.tolist())
        r2 = minimize(Fe, x0, method='BFGS', options={'gtol': 1e-10, 'maxiter': 200})
        if r2.fun < fbest[0]: fbest = (float(r2.fun), r2.x.tolist())
    out = dict(N=N, p=1, ground_energy=-4.0, max_ground_prob=best[0],
               best_angle=best[1], min_energy=fbest[0], f_angle=fbest[1],
               threshold=0.9, eta_success=(best[0] >= 0.9),
               ok=(best[0] < 0.9 and abs(fbest[0] + 2.0) < 1e-6))
    json.dump(out, open(OUT, 'w'), indent=1)
    print(out)
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
