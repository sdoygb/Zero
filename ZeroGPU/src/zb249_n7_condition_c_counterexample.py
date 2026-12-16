#!/usr/bin/env python3
"""Zb249：N=7 的第一个平凡自同构但条件 C 失败的精确证书。

图 G7：7 顶点 8 边；Aut=1。
H_+ 基下取 A=C+0.731B，简单谱；C,B 耦合图有分量 [63,1]。
孤立本征矢的支撑 16 个计算基态、系数 ±1/4，满足 C v=0、B v=-v。
同时对 graph_atlas 中 144 个 N=7 连通不对称图作同一数值扫描：
99 个耦合图连通，45 个为 [63,1]。
"""
import json, sys
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb249_n7_condition_c_counterexample.json'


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


def main():
    out = {'criteria': []}
    ok = True
    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    N = 7
    G = nx.Graph()
    G.add_nodes_from(range(N))
    edges = [(0, 1), (0, 2), (0, 5), (1, 2), (1, 4), (1, 6), (2, 3), (3, 4)]
    G.add_edges_from(edges)
    aut = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
    rec('P1_aut1', aut == 1, f'aut={aut}')

    Cvec, Cv, B, d, a, mask = build(N, G)
    t = 0.731
    A = np.diag(Cv) + t * B.toarray()
    ev, U = np.linalg.eigh(A)
    rec('P2_simple_spectrum', np.min(np.diff(ev)) > 1e-7, f'min_gap={np.min(np.diff(ev)):.3e}')
    CT = U.T @ (Cv[:, None] * U)
    BT = U.T @ (B @ U)
    scale = max(np.max(np.abs(CT)), np.max(np.abs(BT)))
    tol = 1e-7 * max(1, scale)
    M = (np.abs(CT) > tol) | (np.abs(BT) > tol)
    comps = sorted([len(c) for c in nx.connected_components(nx.from_numpy_array(M))], reverse=True)
    rec('P3_components', comps == [63, 1], f'components={comps}')

    j = [list(c)[0] for c in nx.connected_components(nx.from_numpy_array(M)) if len(c) == 1][0]
    v = U[:, j]
    reps = [x for x in range(a) if abs(v[x]) > 1e-8]
    rec('P4_support8_reps', len(reps) == 8, f'reps={len(reps)}')
    full = {}
    for x in reps:
        s = int(np.sign(v[x]))
        full[x] = s; full[x ^ mask] = s
    rec('P5_full_support16', len(full) == 16, f'full={len(full)}')
    rec('P6_equal_amp', all(abs(abs(v[x]) - 1/np.sqrt(8)) < 1e-7 for x in reps), 'rep amp=1/sqrt8')
    # Exact integer checks
    c_ok = all(Cvec[x] == 0 for x in full)
    rec('P7_C_eigen0', c_ok, 'C_x=0 on all support')
    badB = 0
    for z in range(d):
        tot = 0
        for i in range(N):
            tot += full.get(z ^ (1 << i), 0)
        if tot != -full.get(z, 0):
            badB += 1
    rec('P8_B_eigen_minus1', badB == 0, f'bad target states={badB}')
    hp = all((x ^ mask) in full and full[x] == full[x ^ mask] for x in full)
    rec('P9_parity_plus', hp, 'support complement-closed with equal signs')

    # Exhaustive scan of 144 connected asymmetric graphs on 7 vertices
    atlas = nx.graph_atlas_g()
    counts = {'connected': 0, 'disconnected': 0}
    for H in atlas:
        if H.number_of_nodes() != 7 or not nx.is_connected(H):
            continue
        ah = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(H, H).isomorphisms_iter())
        if ah != 1:
            continue
        Cvec2, Cv2, B2, d2, a2, mask2 = build(7, H)
        A2 = np.diag(Cv2) + t * B2.toarray()
        ev2, U2 = np.linalg.eigh(A2)
        if np.min(np.diff(ev2)) < 1e-10:
            continue
        CT2 = U2.T @ (Cv2[:, None] * U2)
        BT2 = U2.T @ (B2 @ U2)
        sc2 = max(np.max(np.abs(CT2)), np.max(np.abs(BT2)))
        M2 = (np.abs(CT2) > 1e-7*max(1, sc2)) | (np.abs(BT2) > 1e-7*max(1, sc2))
        ncomp = nx.number_connected_components(nx.from_numpy_array(M2))
        counts['connected' if ncomp == 1 else 'disconnected'] += 1
    rec('P10_scan_counts', counts == {'connected': 99, 'disconnected': 45},
        f'counts={counts}')

    out['edges'] = edges
    out['support'] = sorted(full.keys())
    out['signs'] = [full[x] for x in out['support']]
    out['scan_counts'] = counts
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
