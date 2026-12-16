#!/usr/bin/env python3
"""Zb268：N=6 全部连通不对称图（graph_atlas 穷举）的 Lie 闭包维数与 V∞ 公式值。"""
import json, sys, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
from networkx.algorithms.isomorphism import GraphMatcher
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb268_lie_all_n6.json'


def lie_dim(Cmat, Bm, maxdim, tol=1e-8):
    a = Cmat.shape[0]; d = a * a
    basis = []; Q = np.zeros((maxdim, d)); r = 0
    def add(M):
        nonlocal r
        v = M.ravel().copy(); n0 = np.linalg.norm(v)
        if n0 == 0: return
        for _ in range(2):
            proj = Q[:r] @ v; v -= proj @ Q[:r]
        nv = np.linalg.norm(v)
        if nv > tol * n0 and r < maxdim:
            Q[r] = v / nv; basis.append((M / n0).copy()); r += 1
    add(np.eye(a)); add(Cmat); add(Bm)
    i = 0
    while i < len(basis) and r < maxdim:
        M = basis[i]; i += 1
        for Nx in (Cmat, Bm):
            add(Nx @ M - M @ Nx)
    return r


def vinf(N, Cv, B, grid=25):
    b, U = np.linalg.eigh(B.astype(float)); b = np.round(b, 8)
    C_B = U.conj().T @ np.diag(Cv) @ U
    maskC = (Cv[:, None] == Cv[None, :])
    TrC2 = float(np.sum(Cv ** 2)); terms = []
    for beta in np.linspace(0, 2 * np.pi, grid, endpoint=False):
        Dp = np.exp(1j * beta * b); Dm = np.exp(-1j * beta * b)
        Cb = U @ (Dp[:, None] * C_B * Dm[None, :]) @ U.conj().T
        terms.append(float(np.sum((np.abs(Cb) ** 2) * maskC)))
    avg = float(np.mean(terms)); a = len(Cv)
    return TrC2, avg, (TrC2 - avg) / (a * (a + 1))


def main():
    atlas = nx.graph_atlas_g()
    rows = []; ok = True
    for G in atlas:
        if G.number_of_nodes() != 6 or not nx.is_connected(G): continue
        aut = sum(1 for _ in GraphMatcher(G, G).isomorphisms_iter())
        if aut != 1: continue
        N = 6; a = 1 << (N - 1); mask = (1 << N) - 1
        edges = sorted(G.edges())
        Cv = np.array([int(round(float(x))) for x in cost_vec(N, edges)], dtype=int)[:a].astype(float)
        rows_ = []; cols = []
        for x in range(a):
            for i in range(N):
                z = x ^ (1 << i); y = min(z, z ^ mask)
                rows_.append(y); cols.append(x)
        B = sp.csr_matrix((np.ones(len(rows_)), (rows_, cols)), shape=(a, a)).toarray()
        ld = lie_dim(np.diag(Cv), B.astype(float), maxdim=a * a + 5)
        TrC2, avg, V = vinf(N, Cv, B)
        bound = 2 * G.number_of_edges() / (2 ** N + 2)
        rows.append(dict(edges=[list(e) for e in edges], m=G.number_of_edges(), lie_dim=int(ld),
                         TrC2=TrC2, avg=avg, Vinf=V, bound=float(bound), ratio=float(V / bound)))
        print('m', G.number_of_edges(), 'edges', edges, 'lie_dim', ld, 'Vinf', round(V, 6),
              'ratio', round(V / bound, 4), flush=True)
        if ld != a * a or not (0 < V < bound): ok = False
    print('count', len(rows), 'PASS' if ok else 'FAIL')
    json.dump({'rows': rows, 'count': len(rows), 'ok': bool(ok)}, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
