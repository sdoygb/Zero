#!/usr/bin/env python3
"""Zb264：条件 C 不能推出 Zb244 命题2.1（spin-1 反例）；需用 Lie 生成条件 C_L。
并数值验证 N=6 不对称图的 Lie 代数（含 I）维数 = a^2 = 1024。
"""
import json, sys, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb264_lie_condition.json'


def nullity(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s < tol * s[0]) + M.shape[1] - len(s))


def comm_nullity(C, B, plus=False):
    a = C.shape[0]; d = a * a
    I = np.eye(a)
    D1 = np.kron(C, I) + (1 if plus else -1) * np.kron(I, C)
    D2 = np.kron(B, I) + (1 if plus else -1) * np.kron(I, B)
    A1 = np.kron(np.eye(d), D1) - np.kron(D1.T, np.eye(d))
    A2 = np.kron(np.eye(d), D2) - np.kron(D2.T, np.eye(d))
    return nullity(np.vstack([A1, A2]))


def assoc_comm_dim(C, B):
    a = C.shape[0]
    A1 = np.kron(np.eye(a), C) - np.kron(C.T, np.eye(a))
    A2 = np.kron(np.eye(a), B) - np.kron(B.T, np.eye(a))
    return a * a - np.linalg.matrix_rank(np.vstack([A1, A2]), tol=1e-9)


def lie_dim(C, B, maxdim, tol=1e-7):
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
    i = 0
    while i < len(basis) and r < maxdim:
        M = basis[i]; i += 1
        for Nx in (C, B):
            add(Nx @ M - M @ Nx)
    return r


def main():
    # spin-1 counterexample: associative full M_3, Lie so(3), Fix dim 3
    C1 = np.diag([1.0, 0.0, -1.0])
    B1 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], float) / np.sqrt(2)
    a_c = assoc_comm_dim(C1, B1)
    fm = comm_nullity(C1, B1, plus=False)
    fp = comm_nullity(C1, B1, plus=True)
    ld = lie_dim(C1, B1, maxdim=20)
    print('spin1 assoc commutant dim', a_c, 'fix minus', fm, 'fix plus', fp, 'lie dim (incl I)', ld)
    ok_spin = (a_c == 1 and fm == 3 and fp == 3)
    # N=6 asymmetric graph
    edges = [(0, 1), (0, 4), (1, 2), (1, 5), (2, 3), (2, 5), (3, 5), (4, 5)]
    N = 6; G = nx.Graph(edges); a = 1 << (N - 1); mask = (1 << N) - 1
    Cv = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a].astype(float)
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    Bm = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a)).toarray().astype(float)
    t0 = time.time()
    ld6 = lie_dim(np.diag(Cv), Bm, maxdim=a * a + 5)
    print('N6 lie dim incl I', ld6, 'a^2', a * a, 't', round(time.time() - t0, 2))
    ok = bool(ok_spin and ld6 == a * a)
    print('PASS' if ok else 'FAIL', 'all')
    json.dump({'spin1_assoc_comm_dim': int(a_c), 'spin1_fix_minus': int(fm),
               'spin1_fix_plus': int(fp), 'spin1_lie_dim': int(ld), 'N6_lie_dim': int(ld6),
               'N6_a2': int(a * a), 'N6_edges': edges, 'ok': ok}, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
