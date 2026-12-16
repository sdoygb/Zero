#!/usr/bin/env python3
"""Zb238：一般 D-正则图的全参数同时大 —— 局域边型分解与紧性。

判据组（P1–P3）：
P1  对 p=2,3、D=3、N=6,8,10 的若干图，同一局域边型（半径 r=p+1）
    的边期望函数在随机角点上相同（误差 <1e-10）。
P2  逐边期望之和等于总 C（精确到浮点误差），并且 C/m 只依赖边型权重 w。
P3  样本角点上所有 2p 个方向的 F_j/N² 均 >0（记录最小值）。

FAIL 语义：P1/P2 为硬断言；P3 为硬断言（全正）。
"""
import sys, json
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb238_local_types_all_graphs.json'


def edge_type_signature(G, u, v, r):
    """Return canonical-ish rooted edge neighborhood: (nodes list, edges list)."""
    # BFS distances from {u,v}
    dist = {u: 0, v: 0}
    frontier = [(u, 0), (v, 0)]
    while frontier:
        x, d = frontier.pop(0)
        if d >= r:
            continue
        for y in G.neighbors(x):
            if y not in dist:
                dist[y] = d+1
                frontier.append((y, d+1))
    nodes = sorted(dist.keys())
    H = G.subgraph(nodes).copy()
    root_nodes = {u, v}
    for x in H.nodes():
        H.nodes[x]['root'] = 1 if x in root_nodes else 0
    for a, b in H.edges():
        H.edges[a, b]['root_edge'] = 1 if {a, b} == {u, v} else 0
    return H


def assign_types(G, r):
    """Return dict edge->type_index and list of representative subgraphs."""
    reps = []
    etype = {}
    for e in sorted(G.edges()):
        H = edge_type_signature(G, e[0], e[1], r)
        found = None
        for idx, R in enumerate(reps):
            if (H.number_of_nodes() == R.number_of_nodes() and
                H.number_of_edges() == R.number_of_edges() and
                nx.is_isomorphic(H, R,
                                 node_match=lambda a, b: a['root'] == b['root'],
                                 edge_match=lambda a, b: a['root_edge'] == b['root_edge'])):
                found = idx; break
        if found is None:
            reps.append(H); found = len(reps)-1
        etype[e] = found
    return etype, reps


def edge_expectations(G, N, C, b, g):
    psi0 = np.ones(1 << N, complex)/SQ(1 << N)
    psi = state(psi0, b, g, N, C)
    probs = np.abs(psi)**2
    idx = np.arange(1 << N)
    out = {}
    for (i, j) in sorted(G.edges()):
        sign = 1 - 2*(((idx >> i) & 1) ^ ((idx >> j) & 1))
        out[(i, j)] = float(np.dot(probs, sign))
    return out


def directional_vars(N, C, p, theta, grid=32):
    psi0 = np.ones(1 << N, complex)/SQ(1 << N)
    ts = np.linspace(0, 2*np.pi, grid, endpoint=False)
    out = []
    for j in range(2*p):
        vals = []
        for t in ts:
            th = list(theta); th[j] = t
            s = state(psi0, th[:p], th[p:], N, C)
            vals.append(np.real(np.vdot(s, C*s)))
        out.append(float(np.var(vals)))
    return out


def main():
    out = {'criteria': [], 'graphs': []}
    crit = []; ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    p1_ok = True; p2_ok = True; p3_ok = True
    for p in [2, 3]:
        for N in [6, 8, 10]:
            if N == 6 and p == 2:
                G = nx.random_regular_graph(3, N, seed=5)
            elif N == 6:
                G = nx.random_regular_graph(3, N, seed=7)
            elif N == 8:
                G = nx.random_regular_graph(3, N, seed=5)
            else:
                G = nx.random_regular_graph(3, N, seed=5)
            C = cost_vec(N, sorted(G.edges()))
            m = G.number_of_edges()
            r = p + 1
            etype, reps = assign_types(G, r)
            # P1 same type => same expectation over random angles
            max_diff = 0.0
            for trial in range(3):
                b = rng.uniform(0, 2*np.pi, p); g = rng.uniform(0, 2*np.pi, p)
                E = edge_expectations(G, N, C, b, g)
                # group by type
                for t in range(len(reps)):
                    vals = [E[e] for e in E if etype[e] == t]
                    if vals:
                        max_diff = max(max_diff, max(vals) - min(vals))
            if max_diff > 1e-10:
                p1_ok = False
            # P2 sum of edge expectations = <C>
            b = rng.uniform(0, 2*np.pi, p); g = rng.uniform(0, 2*np.pi, p)
            E = edge_expectations(G, N, C, b, g)
            psi0 = np.ones(1 << N, complex)/SQ(1 << N)
            s = state(psi0, b, g, N, C)
            cmean = float(np.real(np.vdot(s, C*s)))
            if abs(sum(E.values()) - cmean) > 1e-10:
                p2_ok = False
            # P3 sample all directions positive
            theta = np.concatenate([b, g])
            F = directional_vars(N, C, p, theta)
            vals = [x/(N*N) for x in F]
            if min(vals) <= 0:
                p3_ok = False
            row = dict(p=p, N=N, n_types=len(reps), max_same_type_diff=max_diff,
                       sum_diff=abs(sum(E.values())-cmean),
                       min_F_over_N2=min(vals), vals=vals)
            out['graphs'].append(row)
            print(f'p={p} N={N}: types={len(reps)} same_diff={max_diff:.2e} '
                  f'sum_diff={abs(sum(E.values())-cmean):.2e} minF/N2={min(vals):.5f}')
    record('P1_same_local_type', p1_ok, '同一边型在各边上的期望函数在随机角点相同（<1e-10）')
    record('P2_type_decomposition', p2_ok, '逐边期望之和 = <C>（<1e-10）')
    record('P3_directions_positive', p3_ok, '样本角点所有 2p 方向 F_j/N²>0')

    out['criteria'] = crit; out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
