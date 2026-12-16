#!/usr/bin/env python3
"""Zb254：更小的连通正则条件 C 候选（N=10 的 4-/5-正则图，seed=3）。

对 D=4,5 的 N=10 seed3 图验证连通、D-正则、Aut=1；
在 t=0.3,0.5,0.731,1.0,1.3 下按判据 2.1（A=C_++tB_+ 简单谱 +
C,B 耦合图连通）检查条件 C；并计算条件 (F) 下的 V∞ 公式值。
"""
import json, sys, time, itertools
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb254_small_regular_candidates.json'


def arrays(N, G):
    d = 1 << N; a = d // 2; mask = d - 1
    Cv = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a].astype(float)
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a)).toarray()
    b, U = np.linalg.eigh(B)
    return Cv, B, np.round(b, 8), U, a


def criterion(N, G, t):
    Cv, B, b, U, a = arrays(N, G)
    A = np.diag(Cv) + t * B
    ev, W = np.linalg.eigh(A)
    mg = float(np.min(np.diff(ev)))
    CT = W.T @ (Cv[:, None] * W)
    BT = W.T @ (B @ W)
    W2 = np.maximum(np.abs(CT), np.abs(BT)); np.fill_diagonal(W2, 0.0)
    iu = np.triu_indices(a, 1); w = W2[iu]; order = np.argsort(-w)
    parent = list(range(a))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    cnt = 0; bn = 0.0
    for idx in order:
        i = int(iu[0][idx]); j = int(iu[1][idx])
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj; cnt += 1; bn = float(w[idx])
            if cnt == a - 1: break
    return mg, cnt == a - 1, bn


def formula(N, G, grid):
    Cv, B, b, U, a = arrays(N, G)
    C_B = U.conj().T @ np.diag(Cv) @ U
    maskC = (Cv[:, None] == Cv[None, :])
    TrC = float(np.sum(Cv)); TrC2 = float(np.sum(Cv ** 2))
    betas = np.linspace(0.0, 2.0 * np.pi, grid, endpoint=False)
    terms = []
    for beta in betas:
        Dp = np.exp(1j * beta * b); Dm = np.exp(-1j * beta * b)
        Cb = U @ (Dp[:, None] * C_B * Dm[None, :]) @ U.conj().T
        terms.append(float(np.sum((np.abs(Cb) ** 2) * maskC)))
    avg = float(np.mean(terms))
    return TrC, TrC2, avg, (TrC2 - avg) / (a * (a + 1))


def main():
    out = {'criteria': [], 'rows': []}
    ok = True
    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    for D in [4, 5]:
        N = 10
        G = nx.random_regular_graph(D, N, seed=3)
        key = f'reg{D}_N10_seed3'
        rec(f'{key}_regular', nx.is_connected(G) and all(deg == D for _, deg in G.degree()),
            f'connected={nx.is_connected(G)}, m={G.number_of_edges()}')
        aut = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
        rec(f'{key}_aut1', aut == 1, f'aut={aut}')
        for t in [0.3, 0.5, 0.731, 1.0, 1.3]:
            mg, conn, bn = criterion(N, G, t)
            rec(f'{key}_condC_t{t}', conn, f'min_gap={mg:.3e}, bottleneck={bn:.3f}')
        res13 = formula(N, G, 13)
        res25 = formula(N, G, 25)
        rec(f'{key}_grid_agree', abs(res13[3] - res25[3]) < 1e-12,
            f'Vinf13={res13[3]:.10f}, Vinf25={res25[3]:.10f}')
        bound = 2 * G.number_of_edges() / (2 ** N + 2)
        rec(f'{key}_below_bound', res25[3] < bound,
            f'Vinf={res25[3]:.8f} < bound={bound:.8f}')
        out['rows'].append(dict(D=D, N=N, seed=3, edges=sorted([list(e) for e in G.edges()]),
                                TrC=res25[0], TrC2=res25[1], avg=res25[2],
                                Vinf=res25[3], bound=bound))

    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
