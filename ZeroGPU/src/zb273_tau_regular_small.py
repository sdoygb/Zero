#!/usr/bin/env python3
"""Zb273：N<=6 全部连通正则图的精确 τ_fix 汇总。"""
import json, sys
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from zb246_true_gap_n4 import hplus_ops, make_T
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb273_tau_regular_small.json'
FILES = ['zb263_tau_exact_n4.json', 'zb267_tau_n5_n6.json', 'zb269_tau_n6_all.json']
REG = {('C4',4),('K4',4),('C5',5),('K5',5),('C6',6),('prism',6),('K33',6),('octahedral',6),('K6',6)}

def small_tau(N):
    G = nx.complete_graph(N); Cp, Bp = hplus_ops(N, G); a = Cp.shape[0]; m = a * a
    T = make_T(Cp, Bp); v0 = np.ones((m, m)) / (a * a); X = v0.copy()
    for _ in range(200): X = T(X)
    Xlim = X; tol = 2.0 ** (-N); X = v0.copy()
    for p in range(0, 301):
        d = float(np.sum(np.linalg.svd(X - Xlim, compute_uv=False)))
        if d <= tol: return p
        X = T(X)
    return None

def main():
    rows = [dict(name='K2', N=2, D=1, tau_fix=small_tau(2)),
            dict(name='K3', N=3, D=2, tau_fix=small_tau(3))]
    for f in FILES:
        d = json.load(open('/Users/oygb/Downloads/Zero/ZeroGPU/results/' + f))
        for r in d['rows']:
            N = r.get('N', 4)
            key = (r['name'], N)
            if key in REG:
                D = r.get('D')
                if D is None:
                    D = {'C4':2,'K4':3,'C5':2,'K5':4}.get(r['name'])
                rows.append(dict(name=r['name'], N=N, D=D, tau_fix=r['tau_fix']))
    seen = set(); uniq = []
    for r in rows:
        key = (r['name'], r['N'])
        if key not in seen:
            seen.add(key); uniq.append(r)
    rows = uniq
    rows.sort(key=lambda x: (x['N'], x['D'], x['name']))
    ok = (len(rows) == 11 and all(x['tau_fix'] is not None for x in rows))
    json.dump({'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    for r in rows: print(r)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
