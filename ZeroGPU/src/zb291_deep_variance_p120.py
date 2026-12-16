#!/usr/bin/env python3
"""Zb291：三张固定 D=4 C_L 图在 p=120 的深层方差 V_p。"""
import json, sys, time
import numpy as np
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
from zb242_connected_deep_phase import var_last
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb291_deep_variance_p120.json'
CASES = [
    ('N10', 10, [(0,2),(0,3),(0,4),(0,9),(1,2),(1,6),(1,7),(1,8),(2,6),(2,7),(3,5),(3,8),(3,9),(4,5),(4,7),(4,8),(5,7),(5,9),(6,8),(6,9)], 0.019660696881091615),
    ('N11', 11, [(0,1),(0,2),(0,3),(0,7),(1,2),(1,9),(1,10),(2,5),(2,7),(3,5),(3,9),(3,10),(4,6),(4,7),(4,8),(4,9),(5,6),(5,10),(6,8),(6,9),(7,8),(8,10)], 0.01083079268292683),
    ('N12', 12, [(0,3),(0,5),(0,6),(0,11),(1,4),(1,5),(1,8),(1,10),(2,3),(2,4),(2,6),(2,8),(3,4),(3,6),(4,9),(5,7),(5,9),(6,11),(7,9),(7,10),(7,11),(8,9),(8,10),(10,11)], 0.005913707906295755),
]

def main():
    p = 120; rows = []; ok = True; t0 = time.time()
    for name, N, edges, vinf in CASES:
        rng = np.random.default_rng(20261218); C = cost_vec(N, edges)
        t1 = time.time(); vals = []
        for _ in range(30):
            b = rng.uniform(0, 2 * np.pi, p); g = rng.uniform(0, 2 * np.pi, p)
            vals.append(var_last(N, C, p, b, g, grid=24))
        mean = float(np.mean(vals)); se = float(np.std(vals) / np.sqrt(len(vals)))
        row = dict(name=name, N=N, D=4, p=p, M=30, mean=mean, se=se,
                   vinf=vinf, diff=mean - vinf, N2=N * N, ratio=mean / (N * N),
                   seconds=round(time.time() - t1, 2))
        rows.append(row); print(row, flush=True)
        ok = ok and row['mean'] > 0 and row['mean'] < row['N2'] / 100
    json.dump({'rows': rows, 'ok': ok, 'seconds': round(time.time() - t0, 2)},
              open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
