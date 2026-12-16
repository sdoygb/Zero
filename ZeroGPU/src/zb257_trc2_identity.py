#!/usr/bin/env python3
"""Zb257：验证 Tr_{H_+} C^2 = a*m（a=2^{N-1}，m=边数）。

对若干连通图（K4, C4, C5, C6, N10 4/5-正则, N12 3/4/5/6-正则）
检查 Tr C_+^2 = a*m，并记录 m/(a+1) 与 2m/(2^N+2) 的相等。
"""
import json, sys
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb257_trc2_identity.json'


def main():
    rows = []
    graphs = [('K4', nx.complete_graph(4)), ('C4', nx.cycle_graph(4)),
              ('C5', nx.cycle_graph(5)), ('C6', nx.cycle_graph(6)),
              ('reg4_N10_s3', nx.random_regular_graph(4, 10, seed=3)),
              ('reg5_N10_s3', nx.random_regular_graph(5, 10, seed=3)),
              ('reg3_N12_s3', nx.random_regular_graph(3, 12, seed=3)),
              ('reg4_N12_s1', nx.random_regular_graph(4, 12, seed=1)),
              ('reg5_N12_s0', nx.random_regular_graph(5, 12, seed=0)),
              ('reg6_N12_s0', nx.random_regular_graph(6, 12, seed=0))]
    ok = True
    for name, G in graphs:
        N = G.number_of_nodes(); a = 1 << (N - 1); m = G.number_of_edges()
        C = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a]
        trc2 = int(np.sum(C ** 2))
        lhs = trc2; rhs = a * m
        bound = 2 * m / (2 ** N + 2)
        bound2 = m / (a + 1)
        cond = (lhs == rhs) and abs(bound - bound2) < 1e-12 and abs(trc2 / (a * (a + 1)) - bound) < 1e-12
        if not cond: ok = False
        rows.append(dict(name=name, N=N, m=m, a=a, TrC2=trc2, am=a * m,
                         bound=bound, bound2=bound2, pass_=bool(cond)))
        print(('PASS' if cond else 'FAIL'), name, f'N={N} m={m} TrC2={trc2} am={rhs} '
              f'2m/(2^N+2)={bound:.8f} m/(a+1)={bound2:.8f}')
    out = {'rows': rows, 'ok': ok,
           'criteria': [{'name': 'TrC2_identity', 'pass': ok,
                         'detail': 'all graphs TrC2=a*m and bound identity'}]}
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', 1 if ok else 0, '/ 1 in all-graphs form; rows', len(rows), 'saved', OUT)


if __name__ == '__main__':
    main()
