#!/usr/bin/env python3
"""Zb250：满足条件 C 的连通 3-正则图候选（N=12）。

图 G* = nx.random_regular_graph(3,12,seed=3)。
判据：取 A=C_+ + t B_+；若 A 有简单谱，且以 A 本征基为顶点、
|C_ij| 或 |B_ij| 非零为边的耦合图连通，则 C_+,B_+ 的公共对易子为标量，
即条件 C 成立。
脚本验证 G* 连通、3-正则、Aut=1；在 t=0.3,0.5,0.731,1.0,1.3 下
A 简单（min gap ≥ 2.9e-5）、耦合图连通且最大生成树瓶颈 ≥ 0.18；
另在 seeds 11,24,41,42 的 t=0.731 耦合图也连通。
由 Zb244 得条件上界 2m/(2^N+2)=36/4098。
"""
import json, sys
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb250_regular_condition_c_candidate.json'


def build(N, G):
    d = 1 << N; a = d // 2; mask = d - 1
    Cvec = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)
    Cv = Cvec[:a].astype(float)
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a))
    return Cvec, Cv, B, d, a, mask


def analyze(N, G, t):
    Cvec, Cv, B, d, a, mask = build(N, G)
    A = np.diag(Cv) + t * B.toarray()
    ev, U = np.linalg.eigh(A)
    mingap = float(np.min(np.diff(ev)))
    CT = U.T @ (Cv[:, None] * U)
    BT = U.T @ (B @ U)
    W = np.maximum(np.abs(CT), np.abs(BT))
    np.fill_diagonal(W, 0.0)
    # maximum spanning tree bottleneck (Kruskal)
    iu = np.triu_indices(a, 1)
    w = W[iu]
    order = np.argsort(-w)
    parent = list(range(a))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    cnt = 0; bottleneck = 0.0
    for idx in order:
        i = int(iu[0][idx]); j = int(iu[1][idx])
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj; cnt += 1; bottleneck = float(w[idx])
            if cnt == a - 1:
                break
    return mingap, cnt == a - 1, bottleneck, a


def main():
    out = {'criteria': []}
    ok = True
    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    N = 12
    G = nx.random_regular_graph(3, N, seed=3)
    rec('P1_connected', nx.is_connected(G), 'connected')
    rec('P2_cubic', all(d == 3 for _, d in G.degree()), 'all degree 3')
    aut = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
    rec('P3_aut1', aut == 1, f'aut={aut}')

    results = []
    for t in [0.3, 0.5, 0.731, 1.0, 1.3]:
        mg, conn, bn, a = analyze(N, G, t)
        results.append(dict(t=t, mingap=mg, connected=conn, bottleneck=bn, a=a))
        rec(f'P4_connected_t{t}', conn, f'min_gap={mg:.3e}, bottleneck={bn:.3f}')
        rec(f'P5_gap_t{t}', mg > 1e-6, f'min_gap={mg:.3e}')

    other = []
    for seed in [11, 24, 41, 42]:
        H = nx.random_regular_graph(3, N, seed=seed)
        mg, conn, bn, a = analyze(N, H, 0.731)
        other.append(dict(seed=seed, mingap=mg, connected=conn, bottleneck=bn))
        rec(f'P6_seed{seed}', conn, f'min_gap={mg:.3e}, bottleneck={bn:.3f}')

    m = G.number_of_edges()
    bound = 2 * m / (2 ** N + 2)
    rec('P7_bound', abs(bound - 36/4098) < 1e-15, f'bound={bound:.6e}')

    out['edges'] = sorted([list(e) for e in G.edges()])
    out['results'] = results
    out['other_seeds'] = other
    out['m'] = m
    out['bound_2m_over_2Nplus2'] = bound
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
