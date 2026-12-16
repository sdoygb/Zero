#!/usr/bin/env python3
"""Zb280：N=12,D=4 C_L 图在 p=30,60 的深层方差 V_p。"""
import json, sys, time
import numpy as np
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
from zb242_connected_deep_phase import var_last
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb280_deep_variance_third.json'
N = 12
EDGES = sorted([(0,3),(0,5),(0,6),(0,11),(1,4),(1,5),(1,8),(1,10),(2,3),(2,4),(2,6),(2,8),
                (3,4),(3,6),(4,9),(5,7),(5,9),(6,11),(7,9),(7,10),(7,11),(8,9),(8,10),(10,11)])

def main():
    rng = np.random.default_rng(20261217); C = cost_vec(N, EDGES); rows = []
    for p in [30, 60]:
        t0 = time.time(); vals = []
        for _ in range(30):
            b = rng.uniform(0, 2 * np.pi, p); g = rng.uniform(0, 2 * np.pi, p)
            vals.append(var_last(N, C, p, b, g, grid=24))
        mean = float(np.mean(vals)); se = float(np.std(vals) / np.sqrt(len(vals)))
        rows.append(dict(N=N, D=4, p=p, M=30, mean=mean, se=se,
                         N2=N * N, ratio=mean / (N * N),
                         seconds=round(time.time() - t0, 2)))
        print(rows[-1], flush=True)
    ok = all(r['mean'] > 0 and r['mean'] < r['N2'] / 100 for r in rows)
    json.dump({'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
