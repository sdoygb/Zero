#!/usr/bin/env python3
"""Zb269：N=6 全部连通正则图（D=2,3,4,5）的 τ_fix 汇总。"""
import json, sys, time
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from zb246_true_gap_n4 import hplus_ops, make_T
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb269_tau_n6_all.json'

def tau_fix(name, N, G, P=200, maxp=300):
    t0 = time.time()
    Cp, Bp = hplus_ops(N, G); a = Cp.shape[0]; m = a * a
    T = make_T(Cp, Bp); v0 = np.ones((m, m)) / (a * a)
    X = v0.copy()
    for _ in range(P): X = T(X)
    Xlim = X; tol = 2.0 ** (-N); X = v0.copy()
    tau = None; d1 = None; dt = None
    for p in range(0, maxp + 1):
        d = float(np.sum(np.linalg.svd(X - Xlim, compute_uv=False)))
        if p == 1: d1 = d
        if d <= tol:
            tau = p; dt = d; break
        X = T(X)
    return dict(name=name, N=N, D=G.number_of_edges() * 2 // N, a=a, m=m,
                tol=tol, tau_fix=tau, dist1=d1, dist_tau=dt,
                seconds=round(time.time() - t0, 2))

def main():
    G = nx.complete_multipartite_graph(2, 2, 2)
    octa = tau_fix('octahedral', 6, G)
    rows = []
    for src in ['zb267_tau_n5_n6.json', 'zb268_tau_n6_graphs.json']:
        d = json.load(open('/Users/oygb/Downloads/Zero/ZeroGPU/results/' + src))
        rows += [r for r in d['rows'] if r['N'] == 6]
    rows.append(octa)
    rows.sort(key=lambda r: (r['D'], r['name']))
    ok = all(r['tau_fix'] is not None for r in rows)
    json.dump({'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    for r in rows: print(r, flush=True)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
