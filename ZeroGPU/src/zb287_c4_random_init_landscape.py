#!/usr/bin/env python3
"""Zb287：C4 上 p=1,p=2 的 200 次随机初始化 BFGS 统计。"""
import json, sys, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb287_c4_random_init_landscape.json'

def main():
    N = 4; edges = [(0,1),(1,2),(2,3),(3,0)]
    C = cost_vec(N, edges); psi0 = np.ones(1 << N, complex) / SQ(1 << N)
    mask = (C == -4); rows = []; t0 = time.time()
    for p in [1, 2]:
        rng = np.random.default_rng(1); vals = []
        for _ in range(200):
            x0 = rng.uniform(0, 2 * np.pi, 2 * p)
            def neg(x):
                s = state(psi0, x[:p], x[p:], N, C)
                return -float(np.sum(np.abs(s[mask]) ** 2))
            r = minimize(neg, x0, method='BFGS', options={'maxiter': 200, 'gtol': 1e-9})
            vals.append(-float(r.fun))
        vals = np.array(vals)
        row = dict(p=p, starts=200, min=float(vals.min()), median=float(np.median(vals)),
                   max=float(vals.max()), n_gt_09=int((vals > 0.9).sum()),
                   unique_rounded=int(len(np.unique(np.round(vals, 4)))),
                   seconds=round(time.time() - t0, 2))
        rows.append(row); print(row, flush=True)
    ok = rows[0]['unique_rounded'] == 1 and rows[1]['unique_rounded'] == 1 and rows[1]['n_gt_09'] == 200
    json.dump({'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
