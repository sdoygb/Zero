#!/usr/bin/env python3
"""Zb245：条件 (C) 的对称性障碍与小图验证。

对 N<=6 的图在 H_+ 上精确计算 C_+,B_+ 的公共对易子空间维数
（nullity=1 即条件 C 成立）；并统计若干图的 automorphism 数。
判据：P1 asym6 nullity=1；P2 prism6/K33 nullity>1；P3 Frucht aut=1；
P4 reg3_8/reg3_10 aut>1；P5 K4/C4 nullity>1。
"""
import sys, json
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec

OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb245_symmetry_obstruction.json'


def find_asym(N=6, seed=1):
    rng = np.random.default_rng(seed)
    for _ in range(500):
        G = nx.gnp_random_graph(N, 0.45, seed=int(rng.integers(1e9)))
        if nx.is_connected(G):
            cnt = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
            if cnt == 1 and G.number_of_edges() >= N:
                return G
    raise RuntimeError('no asymmetric graph found')


def commutant_nullity(N, G):
    d = 1 << N
    Cvec = cost_vec(N, sorted(G.edges()))
    C = np.diag(np.array([float(x) for x in Cvec]))
    B = np.zeros((d, d))
    for i in range(d):
        for j in range(N):
            B[i ^ (1 << j), i] += 1
    X = np.array([[0, 1], [1, 0]], dtype=float)
    P = np.array([[1.0]])
    for _ in range(N):
        P = np.kron(P, X)
    ev, U = np.linalg.eigh(P)
    U = U[:, ev > 0.5]
    a = U.shape[1]
    Cp = U.T @ C @ U
    Bp = U.T @ B @ U
    I = np.eye(a)
    adC = np.kron(I, Cp) - np.kron(Cp.T, I)
    adB = np.kron(I, Bp) - np.kron(Bp.T, I)
    M = np.vstack([adC, adB])
    s = np.linalg.svd(M, compute_uv=False)
    tol = max(a*a*1e-10, 1e-8)
    rank = int(np.sum(s > tol))
    return a, int(a*a-rank), float(s[0])


def aut_count(G):
    return sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())


def main():
    out = {'criteria': [], 'nullity': [], 'aut': []}
    ok = True

    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    asym6 = find_asym()
    for name, G in [('K4', nx.complete_graph(4)), ('C4', nx.cycle_graph(4)),
                    ('asym6', asym6), ('prism6', nx.circular_ladder_graph(3)),
                    ('K33', nx.complete_bipartite_graph(3, 3))]:
        a, nul, sv = commutant_nullity(G.number_of_nodes(), G)
        out['nullity'].append(dict(name=name, N=G.number_of_nodes(),
                                   m=G.number_of_edges(), a=a, nullity=nul, s0=sv))
        print(name, 'N', G.number_of_nodes(), 'm', G.number_of_edges(),
              'a', a, 'nullity', nul, 's0', round(sv, 6))

    graphs = [('K4', nx.complete_graph(4)), ('C4', nx.cycle_graph(4)),
              ('C5', nx.cycle_graph(5)), ('asym6', asym6),
              ('reg3_8', nx.random_regular_graph(3, 8, seed=5)),
              ('reg3_10', nx.random_regular_graph(3, 10, seed=5)),
              ('frucht', nx.frucht_graph())]
    for name, G in graphs:
        ac = aut_count(G)
        out['aut'].append(dict(name=name, N=G.number_of_nodes(), aut=ac))
        print(name, 'N', G.number_of_nodes(), 'aut', ac)

    d = {x['name']: x for x in out['nullity']}
    da = {x['name']: x for x in out['aut']}
    rec('P1_asym6_full', d['asym6']['nullity'] == 1, 'asym6 公共对易子维数=1')
    rec('P2_symmetric_gt1', d['prism6']['nullity'] > 1 and d['K33']['nullity'] > 1,
        'prism6/K33 对易子维数>1')
    rec('P3_frucht_aut1', da['frucht']['aut'] == 1, 'Frucht aut=1')
    rec('P4_random_aut_gt1', da['reg3_8']['aut'] > 1 and da['reg3_10']['aut'] > 1,
        'reg3_8/reg3_10 aut>1')
    rec('P5_highsym_gt1', d['K4']['nullity'] > 1 and d['C4']['nullity'] > 1,
        'K4/C4 对易子维数>1')
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
