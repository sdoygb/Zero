#!/usr/bin/env python3
"""Zb246：N<=6 连通图条件 C 的穷举验证。

对 graph_atlas_g 中所有 N<=6 的连通图统计自同构数；
对自同构数为 1 的图精确计算 H_+ 上 C_+,B_+ 的公共对易子维数。
判据：P1 恰有 8 个 N=6 连通不对称图；P2 它们全部 nullity=1；
P3 所有 N<=6 连通且 aut=1 的图 nullity=1。
"""
import sys, json
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb246_condition_c_enumeration.json'


def aut_count(G):
    return sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())


def nullity(N, G):
    d = 1 << N
    C = np.diag(np.array([float(x) for x in cost_vec(N, sorted(G.edges()))]))
    B = np.zeros((d, d))
    for i in range(d):
        for j in range(N):
            B[i ^ (1 << j), i] += 1
    X = np.array([[0, 1], [1, 0]], float)
    P = np.array([[1.0]])
    for _ in range(N):
        P = np.kron(P, X)
    ev, U = np.linalg.eigh(P)
    U = U[:, ev > 0.5]
    a = U.shape[1]
    Cp = U.T @ C @ U
    Bp = U.T @ B @ U
    I = np.eye(a)
    M = np.vstack([np.kron(I, Cp) - np.kron(Cp.T, I),
                   np.kron(I, Bp) - np.kron(Bp.T, I)])
    s = np.linalg.svd(M, compute_uv=False)
    tol = max(a*a*1e-10, 1e-8)
    return a, int(a*a - np.sum(s > tol))


def main():
    out = {'criteria': [], 'rows': [], 'counts': {}}
    ok = True

    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    n6_asym = 0
    all_asym_null1 = True
    for G in nx.graph_atlas_g():
        N = G.number_of_nodes()
        if N < 1 or N > 6 or not nx.is_connected(G):
            continue
        aut = aut_count(G)
        out['counts'][str(N)] = out['counts'].get(str(N), 0) + 1
        if aut == 1:
            a, nul = nullity(N, G)
            row = dict(N=N, m=G.number_of_edges(), a=a, nullity=nul)
            out['rows'].append(row)
            if N == 6:
                n6_asym += 1
            if nul != 1:
                all_asym_null1 = False
            print('asym', row)
    rec('P1_eight_asym6', n6_asym == 8, f'N=6 连通不对称图数={n6_asym}')
    rec('P2_all_null1', all_asym_null1, f'所有 aut=1 的连通图 nullity=1: {all_asym_null1}')
    rec('P3_all_asym', len(out['rows']) == 9, f'总计 aut=1 的连通图数={len(out["rows"])}（含 N=1）')
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
