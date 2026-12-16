#!/usr/bin/env python3
"""Zb262：N=10 多度正则条件 C 候选的 V∞/上界 比值统计。"""
import json, sys, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
from networkx.algorithms.isomorphism import GraphMatcher
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb262_ratio_survey_n10.json'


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


def condC(N, G, t=0.731):
    Cv, B, b, U, a = arrays(N, G)
    A = np.diag(Cv) + t * B
    ev, W = np.linalg.eigh(A)
    mg = float(np.min(np.diff(ev)))
    CT = W.T @ (Cv[:, None] * W); BT = W.T @ (B @ W)
    W2 = np.maximum(np.abs(CT), np.abs(BT)); np.fill_diagonal(W2, 0.0)
    iu = np.triu_indices(a, 1); w = W2[iu]; order = np.argsort(-w)
    parent = list(range(a))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    cnt = 0; bn = 0.0
    for idx in order:
        i = int(iu[0][idx]); j = int(iu[1][idx]); ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj; cnt += 1; bn = float(w[idx])
            if cnt == a - 1: break
    return mg, cnt == a - 1, bn


def formula(N, G, grid=13):
    Cv, B, b, U, a = arrays(N, G)
    C_B = U.conj().T @ np.diag(Cv) @ U
    maskC = (Cv[:, None] == Cv[None, :])
    TrC2 = float(np.sum(Cv ** 2))
    terms = []
    for beta in np.linspace(0, 2 * np.pi, grid, endpoint=False):
        Dp = np.exp(1j * beta * b); Dm = np.exp(-1j * beta * b)
        Cb = U @ (Dp[:, None] * C_B * Dm[None, :]) @ U.conj().T
        terms.append(float(np.sum((np.abs(Cb) ** 2) * maskC)))
    avg = float(np.mean(terms))
    return TrC2, avg, (TrC2 - avg) / (a * (a + 1))


def main():
    rows = []; ok = True
    for D in [4, 5, 6, 7, 8]:
        cnt = 0
        for seed in range(20):
            G = nx.random_regular_graph(D, 10, seed=seed)
            if not nx.is_connected(G): continue
            if sum(1 for _ in GraphMatcher(G, G).isomorphisms_iter()) != 1: continue
            mg, conn, bn = condC(10, G)
            if not conn: continue
            TrC2, avg, V = formula(10, G)
            bound = 2 * G.number_of_edges() / (2 ** 10 + 2)
            ratio = V / bound
            rows.append(dict(D=D, seed=seed, m=G.number_of_edges(), min_gap=mg, bottleneck=bn,
                             TrC2=TrC2, avg=avg, Vinf=V, bound=bound, ratio=ratio))
            print(('PASS' if 0 < ratio < 1 else 'FAIL'), D, seed, f'ratio={ratio:.4f}', flush=True)
            if not (0 < ratio < 1): ok = False
            cnt += 1
        print('D', D, 'candidates', cnt, flush=True)
    ratios = [r['ratio'] for r in rows]
    summary = {'n': len(rows), 'ratio_min': float(min(ratios)) if ratios else None,
               'ratio_max': float(max(ratios)) if ratios else None,
               'ratio_mean': float(np.mean(ratios)) if ratios else None}
    print('summary', summary)
    json.dump({'rows': rows, 'summary': summary, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
