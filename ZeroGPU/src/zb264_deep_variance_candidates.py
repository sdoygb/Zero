#!/usr/bin/env python3
"""Zb264：N=10,11 固定 D=4 C_L 图的深层方差 V_p 数值扫描。"""
import json, sys, time
import numpy as np
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
from zb242_connected_deep_phase import var_last
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb264_deep_variance_candidates.json'

GRAPHS = [
    ('N10', 10, [(0,2),(0,3),(0,4),(0,9),(1,2),(1,6),(1,7),(1,8),(2,6),(2,7),
                 (3,5),(3,8),(3,9),(4,5),(4,7),(4,8),(5,7),(5,9),(6,8),(6,9)]),
    ('N11', 11, [(0,1),(0,2),(0,3),(0,7),(1,2),(1,9),(1,10),(2,5),(2,7),(3,5),(3,9),(3,10),
                 (4,6),(4,7),(4,8),(4,9),(5,6),(5,10),(6,8),(6,9),(7,8),(8,10)]),
]

def main():
    rng = np.random.default_rng(20261215)
    rows = []; ok = True
    for name, N, edges in GRAPHS:
        C = cost_vec(N, sorted(edges))
        for p in [10, 20, 30]:
            t0 = time.time(); vals = []
            for _ in range(30):
                b = rng.uniform(0, 2 * np.pi, p); g = rng.uniform(0, 2 * np.pi, p)
                vals.append(var_last(N, C, p, b, g, grid=24))
            mean = float(np.mean(vals)); se = float(np.std(vals) / np.sqrt(len(vals)))
            good = mean > 0
            ok = ok and good
            rows.append(dict(name=name, N=N, D=4, p=p, M=30,
                             mean=mean, se=se, N2=N * N,
                             ratio=mean / (N * N), seconds=round(time.time() - t0, 2)))
            print(rows[-1], flush=True)
    # hard criterion: all positive and at p=30 below N^2/10
    ok = ok and all(r['mean'] < r['N2'] / 10 for r in rows if r['p'] == 30)
    json.dump({'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
