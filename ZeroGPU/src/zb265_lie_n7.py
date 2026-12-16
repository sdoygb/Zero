#!/usr/bin/env python3
"""Zb265：N=7 精确条件 C 图（Zb261）的 Lie 闭包维数（含 I）数值验证。"""
import json, sys, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb265_lie_n7.json'


def lie_dim(C, B, maxdim, tol=1e-9):
    a = C.shape[0]; d = a * a
    basis = []; Q = np.zeros((maxdim, d)); r = 0
    def add(M):
        nonlocal r
        v = M.ravel().copy(); n0 = np.linalg.norm(v)
        if n0 == 0: return
        for _ in range(2):
            proj = Q[:r] @ v
            v -= proj @ Q[:r]
        nv = np.linalg.norm(v)
        if nv > tol * n0 and r < maxdim:
            Q[r] = v / nv
            basis.append((M / n0).copy())
            r += 1
    add(np.eye(a)); add(C); add(B)
    i = 0; t0 = time.time()
    while i < len(basis) and r < maxdim:
        M = basis[i]; i += 1
        for Nx in (C, B):
            add(Nx @ M - M @ Nx)
        if i % 200 == 0:
            print('i', i, 'dim', r, 't', round(time.time() - t0, 1), flush=True)
    return r, time.time() - t0, i


def main():
    edges = [(0, 4), (0, 6), (1, 4), (2, 5), (2, 6), (3, 5), (4, 6)]
    N = 7; G = nx.Graph(edges); a = 1 << (N - 1); mask = (1 << N) - 1
    Cv = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a].astype(float)
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    Bm = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a)).toarray().astype(float)
    r, t, i = lie_dim(np.diag(Cv), Bm, maxdim=a * a + 5)
    print('N7 lie dim incl I', r, 'a^2', a * a, 't', round(t, 2))
    ok = (r == a * a)
    print('PASS' if ok else 'FAIL', 'C_L on N7')
    json.dump({'edges': edges, 'a': a, 'a2': a * a, 'lie_dim': r, 'seconds': t,
               'processed': i, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
