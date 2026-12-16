#!/usr/bin/env python3
"""Zb255：N=10,D=4 非对称正则图通过简单谱-循环判据（数值候选）。"""
import json, numpy as np, networkx as nx
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb255_fixed_d_candidate.json'
EDGES = [(0,2),(0,3),(0,4),(0,9),(1,2),(1,6),(1,7),(1,8),(2,6),(2,7),
         (3,5),(3,8),(3,9),(4,5),(4,7),(4,8),(5,7),(5,9),(6,8),(6,9)]

def ops(N, edges):
    a = 1 << (N - 1); full = (1 << N) - 1
    C = np.diag([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
                 for x in range(a)]).astype(float)
    B = np.zeros((a, a))
    for s in range(a):
        for i in range(N):
            t = s ^ (1 << i); r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
            B[r, s] += 1
    return C, B

def main():
    N = 10; edges = sorted(EDGES); G = nx.Graph(); G.add_nodes_from(range(N)); G.add_edges_from(edges)
    aut = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
    C, B = ops(N, edges); a = C.shape[0]
    rows = []
    for t in [0.731, 1.3]:
        H = C + t * B; ev, U = np.linalg.eigh(H)
        eg = float(np.min(np.diff(ev)))
        diffs = (ev[:, None] - ev[None, :])[~np.eye(a, dtype=bool)]
        dg = float(np.min(np.diff(np.sort(diffs))))
        X = C + 0.37 * B  # X∈g，检查本征基下非对角元
        Y = U.T @ X @ U; off = Y[~np.eye(a, dtype=bool)]
        zeros = int(np.sum(np.abs(off) < 1e-8)); mo = float(np.min(np.abs(off)))
        rows.append(dict(t=t, eig_gap=eg, diff_gap=dg, zeros=zeros, min_off=mo))
    ok = (aut == 1 and nx.is_connected(G) and G.number_of_edges() == 20 and
          all(r['eig_gap'] > 1e-5 and r['diff_gap'] > 1e-11 and r['zeros'] == 0 for r in rows))
    out = dict(N=N, D=4, a=a, m=G.number_of_edges(), aut=aut, connected=bool(nx.is_connected(G)), edges=edges, rows=rows, ok=ok)
    json.dump(out, open(OUT, 'w'), indent=1)
    print('N', N, 'D', 4, 'a', a, 'm', G.number_of_edges(), 'aut', aut)
    for r in rows: print(r)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
