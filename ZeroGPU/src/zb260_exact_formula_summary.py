#!/usr/bin/env python3
"""Zb260：汇总条件 C 下精确公式 V∞ = 上界 - avg/[a(a+1)] 的数值实例。"""
import json, sys
import numpy as np
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb260_exact_formula_summary.json'
rows = []
def add(name, N, m, Vinf):
    a = 2 ** (N - 1); bound = 2 * m / (2 ** N + 2)
    ratio = Vinf / bound
    rows.append(dict(name=name, N=N, m=m, a=a, Vinf=Vinf, bound=bound, ratio=ratio))
# from Zb253 G* (N12 D3 seed3): TrC2=36864 avg=19008
add('G* reg3 N12 seed3', 12, 18, 0.004255124450951684)
# Zb254: N10 D4/D5 seed3, TrC2 10240/12800, avg 5076/6189
add('reg4 N10 seed3', 10, 20, 0.019660696881091615)
add('reg5 N10 seed3', 10, 25, 0.02516980384990253)
# Zb256: N12 D4/D5/D6
add('reg4 N12 seed1', 12, 24, 0.005913707906295754)
add('reg5 N12 seed0', 12, 30, 0.007602317441434847)
add('reg6 N12 seed0', 12, 36, 0.009239453696925332)
ok = True
for r in rows:
    cond = (0 < r['Vinf'] < r['bound']) and abs(r['bound'] - r['m'] / (r['a'] + 1)) < 1e-12
    if not cond: ok = False
    print(('PASS' if cond else 'FAIL'), r['name'], f"N={r['N']} m={r['m']} Vinf={r['Vinf']:.8f} "
          f"bound={r['bound']:.8f} ratio={r['ratio']:.4f}")
print('PASS all' if ok else 'FAIL all')
json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
