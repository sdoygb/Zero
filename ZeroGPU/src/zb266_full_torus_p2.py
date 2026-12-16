#!/usr/bin/env python3
"""Zb266：N=2 边 p=2 全环面随机初始化优化成功率（100/100）。"""
import json, sys, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb266_full_torus_p2.json'

def main():
    N = 2; C = cost_vec(N, [(0, 1)]); psi0 = np.ones(1 << N, complex) / SQ(1 << N)
    p = 2
    def F(x):
        b = x[:p]; g = x[p:]
        s = state(psi0, b, g, N, C)
        return float(np.real(np.vdot(s, C * s)))
    rng = np.random.default_rng(42)
    vals = []; t0 = time.time()
    for _ in range(100):
        x0 = rng.uniform(0, 2 * np.pi, 2 * p)
        r = minimize(F, x0, method='BFGS', options={'maxiter': 200, 'gtol': 1e-8})
        vals.append(float(r.fun))
    succ = int(sum(v < -0.99 for v in vals))
    out = dict(N=N, p=p, M=100, success=succ,
               minF=min(vals), maxF=max(vals), meanF=float(np.mean(vals)),
               quantiles=[float(q) for q in np.quantile(vals, [0, .25, .5, .75, 1])],
               seconds=round(time.time() - t0, 2), ok=(succ == 100))
    json.dump(out, open(OUT, 'w'), indent=1)
    print(out)
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
