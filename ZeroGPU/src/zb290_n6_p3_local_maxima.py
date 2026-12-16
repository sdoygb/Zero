#!/usr/bin/env python3
"""Zb290：N=6 的正则图 p=3 随机初始化 BFGS 的局部极大结构与阈值成功率。"""
import json, sys, time
import numpy as np
import networkx as nx
from scipy.optimize import minimize
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb290_n6_p3_local_maxima.json'

def prism():
    G = nx.Graph(); G.add_edges_from([(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)]); return G

def k33():
    G = nx.Graph()
    for i in range(3):
        for j in range(3): G.add_edge(i, 3 + j)
    return G

def main():
    N = 6; p = 3; rows = []; t0 = time.time()
    graphs = [('prism', prism()), ('K33', k33()), ('octahedral', nx.complete_multipartite_graph(2,2,2))]
    for name, G in graphs:
        C = cost_vec(N, sorted(G.edges()))
        psi0 = np.ones(1 << N, complex) / SQ(1 << N)
        mask = (C == C.min())
        rng = np.random.default_rng(5); vals = []
        for _ in range(60):
            x0 = rng.uniform(0, 2 * np.pi, 2 * p)
            def neg(x):
                s = state(psi0, x[:p], x[p:], N, C)
                return -float(np.sum(np.abs(s[mask]) ** 2))
            r = minimize(neg, x0, method='BFGS', options={'maxiter': 200, 'gtol': 1e-9})
            vals.append(-float(r.fun))
        vals = np.array(vals)
        u, c = np.unique(np.round(vals, 6), return_counts=True)
        row = dict(name=name, N=N, p=p, starts=60,
                   min=float(vals.min()), median=float(np.median(vals)),
                   max=float(vals.max()), n_gt_09=int((vals > 0.9).sum()),
                   n_clusters=int(len(u)),
                   clusters=[dict(value=float(v), count=int(k)) for v, k in zip(u, c)])
        rows.append(row); print(row, flush=True)
    ok = all(r['n_clusters'] >= 15 for r in rows)
    json.dump({'rows': rows, 'ok': ok, 'seconds': round(time.time() - t0, 2)},
              open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
