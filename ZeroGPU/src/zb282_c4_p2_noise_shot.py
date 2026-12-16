#!/usr/bin/env python3
"""Zb282：C4 p=2 的噪声+有限采样成功率精确曲线。"""
import json, sys, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb282_c4_p2_noise_shot.json'

def main():
    N = 4; C = cost_vec(N, [(0,1),(1,2),(2,3),(3,0)]); psi0 = np.ones(1 << N, complex) / SQ(1 << N)
    p = 2; mask = (C == -4)
    def Pg(x):
        s = state(psi0, x[:p], x[p:], N, C)
        return -float(np.sum(np.abs(s[mask]) ** 2))
    rng = np.random.default_rng(0); best = 0.0; t0 = time.time()
    for _ in range(50):
        r = minimize(Pg, rng.uniform(0, 2 * np.pi, 2 * p), method='BFGS',
                     options={'maxiter': 300, 'gtol': 1e-10})
        if -r.fun > best: best = -float(r.fun)
    rows = []
    for q in [1.0, 0.9, 0.7, 0.5, 0.0]:
        pn = q ** p * best + (1 - q ** p) * 0.125
        shots = {str(M): 1 - (1 - pn) ** M for M in [1, 2, 5, 10]}
        rows.append(dict(q=q, p_noisy_upper=pn, shots=shots))
        print(dict(q=q, p_noisy_upper=pn, shots=shots), flush=True)
    out = dict(N=N, p=p, max_ground_prob=best, rows=rows,
               ok=(abs(best - 1.0) < 1e-8), seconds=round(time.time() - t0, 2))
    json.dump(out, open(OUT, 'w'), indent=1)
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
