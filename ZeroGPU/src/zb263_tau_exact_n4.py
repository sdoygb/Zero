#!/usr/bin/env python3
"""Zb263：N=4 六图真通道到固定空间的精确混合时间 τ_fix 与间隙尺度对照。"""
import json, sys, math, time
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from zb246_true_gap_n4 import hplus_ops, make_T, block_null_basis
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb263_tau_exact_n4.json'

GRAPHS = [
    ('K4', nx.complete_graph(4)),
    ('diamond', nx.Graph([(0,1),(1,2),(2,3),(3,0),(0,2)])),
    ('C4', nx.cycle_graph(4)),
    ('paw', nx.Graph([(0,1),(1,2),(2,0),(2,3)])),
    ('star', nx.star_graph(3)),
    ('P4', nx.path_graph(4)),
]

def orth_basis(basis):
    Q = []
    for B in basis:
        v = B.reshape(-1).copy()
        for u in Q: v -= np.vdot(u, v) * u
        n = np.linalg.norm(v)
        if n > 1e-8: Q.append(v / n)
    return Q

def tau_fix_for(name, G, tol):
    Cp, Bp = hplus_ops(4, G); a = Cp.shape[0]; m = a * a
    T = make_T(Cp, Bp); Q = orth_basis(block_null_basis(Cp, Bp))
    v0 = np.ones((m, m)) / (a * a)
    vv = v0.reshape(-1).copy()
    Pv = sum(np.vdot(u, vv) * u for u in Q).reshape(m, m)
    X = v0.copy(); dists = []
    for p in range(0, 301):
        d = float(np.sum(np.linalg.svd(X - Pv, compute_uv=False)))
        dists.append(d)
        if d <= tol:
            return dict(name=name, fixdim=len(Q), tau_fix=p, dist0=dists[0],
                        dist1=dists[1], dist_tau=d, tail=float(d), seconds=0)
        X = T(X)
    return dict(name=name, fixdim=len(Q), tau_fix=None, dist0=dists[0],
                dist1=dists[1], dist_tau=dists[-1], tail=dists[-1], seconds=0)

def main():
    t0 = time.time(); tol = 2 ** -4
    src = json.load(open('/Users/oygb/Downloads/Zero/ZeroGPU/results/zb246_true_gap_n4.json'))
    by = {r['name']: r for r in src['rows']}
    rows = []
    for name, G in GRAPHS:
        r = tau_fix_for(name, G, tol)
        g = by[name]['gap_true']
        r['gap_true'] = g
        r['tau_gap'] = math.ceil(4 * math.log(2) / g)
        rows.append(r)
        print(r, flush=True)
    ok = all(r['tau_fix'] is not None and r['tau_fix'] <= r['tau_gap'] for r in rows)
    json.dump({'N': 4, 'tolerance': tol, 'rows': rows, 'ok': ok,
               'seconds': round(time.time() - t0, 2)},
              open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
