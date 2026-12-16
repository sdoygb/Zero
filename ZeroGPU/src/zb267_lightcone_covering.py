#!/usr/bin/env python3
"""Zb267：候选正则图的直径与光锥覆盖深度（半径 p ≥ 直径 时覆盖全图）。"""
import json, sys
import numpy as np
import networkx as nx
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb267_lightcone_covering.json'

def load_edges():
    out = []
    # G* N12 D3 seed3
    g = nx.random_regular_graph(3, 12, seed=3)
    out.append(('G*_N12_D3_seed3', g))
    # N=10 D4/D5 seed3
    for D in [4, 5]:
        out.append((f'N10_D{D}_seed3', nx.random_regular_graph(D, 10, seed=3)))
    # N=12 D4 seed1, D5/D6 seed0
    out.append(('N12_D4_seed1', nx.random_regular_graph(4, 12, seed=1)))
    out.append(('N12_D5_seed0', nx.random_regular_graph(5, 12, seed=0)))
    out.append(('N12_D6_seed0', nx.random_regular_graph(6, 12, seed=0)))
    # cycles
    for N in [10, 12, 14, 16, 18]:
        out.append((f'cycle_N{N}', nx.cycle_graph(N)))
    return out

def main():
    rows = []
    for name, G in load_edges():
        N = G.number_of_nodes(); D = int(np.mean([d for _, d in G.degree()]))
        diam = nx.diameter(G)
        # exact ball radius coverage: p_cov = diam (max eccentricity)
        p_cov = max(nx.eccentricity(G).values())
        moore = float(np.log(N) / np.log(max(D - 1, 2))) if D >= 3 else None
        rows.append(dict(name=name, N=N, D=D, diameter=int(diam), p_cov=int(p_cov),
                         log2N=float(np.log2(N)), moore_log=moore))
        print(name, 'N', N, 'D', D, 'diam', diam, 'p_cov', p_cov, 'log2N', round(np.log2(N), 2))
    ok = all(r['diameter'] <= r['N'] for r in rows)
    print('PASS' if ok else 'FAIL', 'coverage finite')
    json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)

if __name__ == '__main__':
    main()
