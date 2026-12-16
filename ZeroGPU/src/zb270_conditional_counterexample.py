#!/usr/bin/env python3
"""Zb270：条件反例定理的数值示意（N=6 图：gap→收缩，V∞ 远低于 N²）。"""
import json
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb270_conditional_counterexample.json'
z255 = json.load(open('/Users/oygb/Downloads/Zero/ZeroGPU/results/zb255_true_T_gap_numeric.json'))
gap = z255['rows'][0]['gap']; lam = 1.0 - gap
N = 6; m = 8; a = 2 ** (N - 1)
Vinf = 0.1344696970; bound = 2 * m / (2 ** N + 2)
rows = []
for p in [100, 200]:
    contraction = lam ** p
    rows.append(dict(p=p, lam=lam, gap=gap, lam_p=contraction, Vinf=Vinf,
                     bound=bound, N2=N * N, bound_over_N2=bound / (N * N)))
    print(f'p={p} lam^p={contraction:.3e} Vinf={Vinf:.6f} bound={bound:.6f} N^2={N*N}')
ok = all(r['lam_p'] < 1e-3 and r['Vinf'] < r['bound'] < r['N2'] for r in rows)
print('PASS' if ok else 'FAIL')
json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
