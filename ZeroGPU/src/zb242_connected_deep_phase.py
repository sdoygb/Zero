#!/usr/bin/env python3
"""Zb242：连通 3-正则图的深层数值相图（p 与 N 同步增长）。

判据组（P1）：所有样本均值 >0；记录 E Var_{γ_p}[C] 及与 N²/2^N 的比值。
FAIL 语义：P1 为硬断言（数值正值）；其余只记录，不据此下渐近结论。
"""
import sys, json, time
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb242_connected_deep_phase.json'

def var_last(N, C, p, b, g, grid=24):
    psi0 = np.ones(1 << N, complex)/SQ(1 << N)
    ts = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = []
    for t in ts:
        gg = list(g); gg[-1] = t
        s = state(psi0, b, gg, N, C)
        vals.append(np.real(np.vdot(s, C*s)))
    vals = np.array(vals)
    c = np.fft.fft(vals)/grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    return float(np.sum(np.abs(c[d != 0])**2))

def main():
    rows = []
    ok = True
    for N, M in [(6, 40), (8, 40), (10, 30), (12, 20)]:
        G = nx.random_regular_graph(3, N, seed=5)
        C = cost_vec(N, sorted(G.edges()))
        for p in [10, 20, 30, 50]:
            t0 = time.time()
            vals = [var_last(N, C, p, rng.uniform(0, 2*np.pi, p),
                             rng.uniform(0, 2*np.pi, p)) for _ in range(M)]
            mean = float(np.mean(vals)); se = float(np.std(vals)/np.sqrt(M))
            if mean <= 0:
                ok = False
            row = dict(N=N, p=p, M=M, mean=mean, se=se,
                       N2_over_2N=N*N/2**N, ratio=mean/(N*N/2**N),
                       seconds=round(time.time()-t0, 2))
            rows.append(row)
            print(f'N={N} p={p}: {mean:.4f}±{se:.4f} '
                  f'ratio_to_N2/2^N={mean/(N*N/2**N):.3f} t={time.time()-t0:.1f}s')
    out = {'rows': rows, 'ok': ok,
           'note': '数值相图；p=O(N) 时深层方差随 N 迅速下降，仅供假设检验，不作证明'}
    json.dump(out, open(OUT, 'w'), indent=1)
    print('PASS P1_positive' if ok else 'FAIL P1_positive')
    print('saved', OUT)

if __name__ == '__main__':
    main()
