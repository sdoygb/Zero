#!/usr/bin/env python3
"""Zb251：深层方差的图族对比（环、4-正则、条件 C 候选、Frucht）。

对每个图族与 p，用网格 24 精确傅里叶求 Var_{γ_p}[C] 的 MC 均值 ± 标准误，
并与 N²/2^N 比较。G*（Zb250 条件 C 候选）另与 Zb244 上界 6/683 比较。
"""
import sys, json, time
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

rng = np.random.default_rng(20261215)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb251_deep_phase_families.json'


def var_last(N, C, p, b, g, grid=24):
    psi0 = np.ones(1 << N, complex) / SQ(1 << N)
    ts = np.linspace(0, 2 * np.pi, grid, endpoint=False)
    vals = []
    for t in ts:
        gg = list(g); gg[-1] = t
        s = state(psi0, b, gg, N, C)
        vals.append(np.real(np.vdot(s, C * s)))
    vals = np.array(vals)
    c = np.fft.fft(vals) / grid
    d = np.round(np.fft.fftfreq(grid, d=1 / grid)).astype(int)
    return float(np.sum(np.abs(c[d != 0]) ** 2))


def scan(name, N, G, ps, M):
    C = cost_vec(N, sorted(G.edges()))
    rows = []
    for p in ps:
        t0 = time.time()
        vals = [var_last(N, C, p, rng.uniform(0, 2 * np.pi, p),
                         rng.uniform(0, 2 * np.pi, p)) for _ in range(M)]
        mean = float(np.mean(vals)); se = float(np.std(vals) / np.sqrt(M))
        row = dict(name=name, N=N, p=p, M=M, mean=mean, se=se,
                   N2_over_2N=N * N / 2 ** N,
                   ratio=mean / (N * N / 2 ** N),
                   seconds=round(time.time() - t0, 2))
        rows.append(row)
        print(f'{name} N={N} p={p}: {mean:.5f}±{se:.5f} '
              f'ratio={row["ratio"]:.3f} t={row["seconds"]}s', flush=True)
    return rows


def main():
    rows = []
    # cycles N=6,8,10,12; M=30 for N<=10, 20 for N=12
    for N in [6, 8, 10, 12]:
        rows += scan('cycle', N, nx.cycle_graph(N), [10, 30, 50],
                     30 if N <= 10 else 20)
    # random 4-regular seed 5
    for N in [6, 8, 10, 12]:
        rows += scan('reg4_seed5', N, nx.random_regular_graph(4, N, seed=5),
                     [10, 30, 50], 30 if N <= 10 else 20)
    # G* condition C candidate, N=12 seed 3
    rows += scan('reg3_seed3_condC', 12,
                 nx.random_regular_graph(3, 12, seed=3),
                 [10, 30, 50, 100], 20)
    # Frucht graph, N=12
    rows += scan('frucht', 12, nx.frucht_graph(), [10, 30, 50, 100], 20)

    out = {'rows': rows, 'bound_condC_6_over_683': 6 / 683,
           'note': '数值相图；不作渐近证明，p=O(N) 深层方差仅供假设检验'}
    json.dump(out, open(OUT, 'w'), indent=1)
    print('saved', OUT)


if __name__ == '__main__':
    main()
