#!/usr/bin/env python3
"""Zb261：N=7 不对称图条件 C 的精确模 p 秩证书。

图 edges=[(0,4),(0,6),(1,4),(2,5),(2,6),(3,5),(4,6)]，a=64。
Condition C 等价于：commutant of C_+,B_+ 为标量。
C_+ 在计算基对角；设 X block-diagonal in C eigenspaces（commuting with C）。
写 [B,X]=0 的线性方程组（S=sum m_lambda^2=868 个未知数，4096 个方程），
在 F_p (p=1009) 上求秩。rank_p <= rank_Q <= S-1=867（scalar I 在核中），
若 rank_p=867 则 rank_Q=867，核维数=1，条件 C 精确成立。
"""
import json, sys, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb261_exact_condition_c_n7.json'
P = 1009


def rank_mod(A, p):
    A = A.copy() % p
    m, n = A.shape
    r = 0
    t0 = time.time()
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] % p:
                piv = i; break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        col = A[r].copy()
        vals = A[r + 1:, c]
        nz = np.nonzero(vals)[0] + r + 1
        if len(nz):
            A[nz] = (A[nz] - np.outer(vals[nz - (r + 1)], col)) % p
        r += 1
        if (c + 1) % 100 == 0:
            print('col', c + 1, 'rank', r, 't', round(time.time() - t0, 1), flush=True)
        if r == m:
            break
    return r


def main():
    edges = [(0, 4), (0, 6), (1, 4), (2, 5), (2, 6), (3, 5), (4, 6)]
    N = 7; G = nx.Graph(edges); a = 1 << (N - 1); mask = (1 << N) - 1
    Cv = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a]
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a)).toarray().astype(int)
    # numeric condition C check
    Cvf = Cv.astype(float); Bf = B.astype(float)
    t = 0.731
    A = np.diag(Cvf) + t * Bf
    ev, W = np.linalg.eigh(A)
    mg = float(np.min(np.diff(ev)))
    CT = W.T @ (Cvf[:, None] * W); BT = W.T @ (Bf @ W)
    W2 = np.maximum(np.abs(CT), np.abs(BT)); np.fill_diagonal(W2, 0)
    iu = np.triu_indices(a, 1); w = W2[iu]; order = np.argsort(-w)
    parent = list(range(a))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    cnt = 0
    for idx in order:
        i = int(iu[0][idx]); j = int(iu[1][idx]); ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj; cnt += 1
            if cnt == a - 1: break
    # exact system: X block-diagonal in C eigenspaces
    vals, counts = np.unique(Cv, return_counts=True)
    groups = [np.where(Cv == v)[0] for v in vals]
    col0 = {}; nvars = 0
    for gi, idx in enumerate(groups):
        m = len(idx)
        col0[gi] = nvars
        nvars += m * m
    # equation index for all (i,j): row=(i,j)
    # Build sparse-ish triplets then dense? 4096 x 868 okay dense.
    M = np.zeros((a * a, nvars), dtype=np.int64)
    gid = -np.ones(a, dtype=int)
    for gi, idx in enumerate(groups):
        gid[idx] = gi
    for i in range(a):
        gi = gid[i]
        for j in range(a):
            gj = gid[j]
            eq = i * a + j
            # B X term: k in group gj: B[i,k] X_gj[k,j]
            idx_gj = groups[gj]
            for kk, k in enumerate(idx_gj):
                if B[i, k]:
                    # X_gj local entry (kk, jjpos)
                    jj = int(np.where(idx_gj == j)[0][0])
                    M[eq, col0[gj] + kk * len(idx_gj) + jj] += B[i, k]
            # - X B term: l in group gi: X_gi[i,l] B[l,j]
            idx_gi = groups[gi]
            ii = int(np.where(idx_gi == i)[0][0])
            for ll, l in enumerate(idx_gi):
                if B[l, j]:
                    M[eq, col0[gi] + ii * len(idx_gi) + ll] -= B[l, j]
    M %= P
    rk = rank_mod(M, P)
    null = nvars - rk
    ok = (rk == nvars - 1)
    # conditional V_inf formula value (under condition C + Zb244 Prop 2.1)
    b_eig, U_eig = np.linalg.eigh(B.astype(float))
    b_eig = np.round(b_eig, 8)
    C_B = U_eig.conj().T @ np.diag(Cvf) @ U_eig
    maskC = (Cvf[:, None] == Cvf[None, :])
    TrC2 = float(np.sum(Cvf ** 2))
    terms = []
    for beta in np.linspace(0, 2 * np.pi, 25, endpoint=False):
        Dp = np.exp(1j * beta * b_eig); Dm = np.exp(-1j * beta * b_eig)
        Cb = U_eig @ (Dp[:, None] * C_B * Dm[None, :]) @ U_eig.conj().T
        terms.append(float(np.sum((np.abs(Cb) ** 2) * maskC)))
    avg = float(np.mean(terms))
    Vinf = (TrC2 - avg) / (a * (a + 1))
    bound = 2 * len(edges) / (2 ** N + 2)
    print('numeric condC connected', cnt == a - 1, 'min_gap', mg)
    print('TrC2', TrC2, 'avg', avg, 'Vinf', Vinf, 'bound', bound, 'ratio', Vinf / bound)
    print('nvars', nvars, 'rank_p', rk, 'nullity_p', null, 'expected_max_rank', nvars - 1)
    print('PASS' if ok else 'FAIL', 'exact condition C')
    json.dump({'edges': edges, 'a': a, 'nvars': nvars, 'p': P, 'rank_p': rk,
               'nullity_p': null, 'numeric_connected': bool(cnt == a - 1),
               'min_gap': mg, 'TrC2': TrC2, 'avg': avg, 'Vinf': Vinf, 'bound': bound, 'ratio': Vinf / bound, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
