#!/usr/bin/env python3
"""Zb268：N=6 的棱柱图、K3,3、K6 的真通道精确混合时间 τ_fix。"""
import json, sys, time
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from zb246_true_gap_n4 import hplus_ops, make_T
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb268_tau_n6_graphs.json'

def prism():
    G = nx.Graph()
    G.add_edges_from([(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)])
    return G

def k33():
    G = nx.Graph()
    for i in range(3):
        for j in range(3):
            G.add_edge(i, 3 + j)
    return G

GRAPHS = [('prism', 6, prism()), ('K33', 6, k33()), ('K6', 6, nx.complete_graph(6))]

def tau_fix(name, N, G, P=200, maxp=300):
    t0 = time.time()
    Cp, Bp = hplus_ops(N, G); a = Cp.shape[0]; m = a * a
    T = make_T(Cp, Bp)
    v0 = np.ones((m, m)) / (a * a)
    X = v0.copy()
    for _ in range(P):
        X = T(X)
    Xlim = X
    tol = 2.0 ** (-N)
    X = v0.copy(); tau = None; dist1 = None; dist_tau = None
    for p in range(0, maxp + 1):
        d = float(np.sum(np.linalg.svd(X - Xlim, compute_uv=False)))
        if p == 1: dist1 = d
        if d <= tol:
            tau = p; dist_tau = d; break
        X = T(X)
    return dict(name=name, N=N, D=G.number_of_edges() * 2 // N, a=a, m=m,
                tol=tol, tau_fix=tau, dist1=dist1, dist_tau=dist_tau,
                seconds=round(time.time() - t0, 2))

def main():
    rows = [tau_fix(name, N, G) for name, N, G in GRAPHS]
    ok = all(r['tau_fix'] is not None for r in rows)
    for r in rows: print(r, flush=True)
    json.dump({'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
