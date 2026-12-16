#!/usr/bin/env python3
"""Zb263：G*（N=12 3-正则 seed3）更深 p 的 Monte Carlo 方差。"""
import json, sys, time
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb263_mc_gstar.json'
rng = np.random.default_rng(20261214)


def var_last(N, C, p, b, g, grid=20):
    ts = np.linspace(0, 2 * np.pi, grid, endpoint=False); vals = []
    for t in ts:
        gg = list(g); gg[-1] = t
        s = state(np.ones(1 << N, complex) / SQ(1 << N), b, gg, N, C)
        vals.append(np.real(np.vdot(s, C * s)))
    vals = np.array(vals); c = np.fft.fft(vals) / grid
    d = np.round(np.fft.fftfreq(grid, d=1 / grid)).astype(int)
    return float(np.sum(np.abs(c[d != 0]) ** 2))


def main():
    N = 12; G = nx.random_regular_graph(3, N, seed=3); C = cost_vec(N, sorted(G.edges()))
    rows = []
    for p in [100, 200]:
        M = 20; vals = []; t0 = time.time()
        for _ in range(M):
            b = rng.uniform(0, 2 * np.pi, p); g = rng.uniform(0, 2 * np.pi, p)
            vals.append(var_last(N, C, p, b, g, grid=20))
        mean = float(np.mean(vals)); se = float(np.std(vals) / np.sqrt(M))
        rows.append(dict(p=p, M=M, grid=20, mean=mean, se=se))
        print('G* p', p, f'mean={mean:.6f} se={se:.6f} t={time.time()-t0:.1f}s', flush=True)
    bound = 36 / 4098; formula = 0.004255124450951684
    print('formula', formula, 'bound', bound)
    ok = all(0 < r['mean'] < bound for r in rows)
    json.dump({'rows': rows, 'formula': formula, 'bound': bound, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL', 'all')


if __name__ == '__main__':
    main()
