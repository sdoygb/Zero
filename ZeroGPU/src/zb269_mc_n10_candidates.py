#!/usr/bin/env python3
"""Zb269：N=10 D4/D5 seed3 条件 C 候选的 p=100,200 MC 方差（对照条件固定值）。"""
import json, sys, time
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb269_mc_n10_candidates.json'
Z254 = json.load(open('/Users/oygb/Downloads/Zero/ZeroGPU/results/zb254_small_regular_candidates.json'))
rng = np.random.default_rng(20261214)


def var_last(N, C, p, b, g, grid=20):
    psi0 = np.ones(1 << N, complex) / SQ(1 << N)
    ts = np.linspace(0, 2 * np.pi, grid, endpoint=False); vals = []
    for t in ts:
        gg = list(g); gg[-1] = t
        s = state(psi0, b, gg, N, C)
        vals.append(np.real(np.vdot(s, C * s)))
    vals = np.array(vals); c = np.fft.fft(vals) / grid
    d = np.round(np.fft.fftfreq(grid, d=1 / grid)).astype(int)
    return float(np.sum(np.abs(c[d != 0]) ** 2))


def main():
    rows = []; ok = True
    for rec in Z254['rows']:
        D = rec['D']; N = rec['N']; edges = [tuple(e) for e in rec['edges']]
        Vinf = rec['Vinf']; bound = rec['bound']
        C = cost_vec(N, edges)
        for p in [100, 200]:
            M = 20; vals = []; t0 = time.time()
            for _ in range(M):
                b = rng.uniform(0, 2 * np.pi, p); g = rng.uniform(0, 2 * np.pi, p)
                vals.append(var_last(N, C, p, b, g, grid=20))
            mean = float(np.mean(vals)); se = float(np.std(vals) / np.sqrt(M))
            rows.append(dict(D=D, N=N, seed=rec['seed'], p=p, M=M, grid=20,
                             mean=mean, se=se, Vinf=Vinf, bound=bound))
            print(f'D={D} N={N} p={p} V={mean:.5f}±{se:.5f} Vinf={Vinf:.5f} '
                  f'bound={bound:.5f} t={time.time()-t0:.1f}s', flush=True)
            if not (0 < mean < bound): ok = False
    json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL', 'all')


if __name__ == '__main__':
    main()
