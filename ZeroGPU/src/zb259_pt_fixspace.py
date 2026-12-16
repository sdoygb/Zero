#!/usr/bin/env python3
"""Zb259：PT2 把差约定的固定空间映到和约定的固定空间（N=6 条件 C 图核对）。

对 X=alpha I + beta Qs（Zb244 差约定固定空间基），验证 T_-(X)=X 且 T_+(PT2 X)=PT2 X，
并验证 PT2(Qs)=F/a。T_± 的固定条件用掩码直接检查：
T_- 保留 c1-c2=c3-c4 / b1-b2=b3-b4；T_+ 保留 c1+c2=c3+c4 / b1+b2=b3+b4。
"""
import json, sys
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb259_pt_fixspace.json'


def main():
    rng = np.random.default_rng(1); G = None
    for _ in range(1000):
        H = nx.gnp_random_graph(6, 0.45, seed=int(rng.integers(1e9)))
        if nx.is_connected(H):
            cnt = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(H, H).isomorphisms_iter())
            if cnt == 1 and H.number_of_edges() >= 6:
                G = H; break
    N = 6; a = 1 << (N - 1); mask = (1 << N) - 1; M = a * a
    Cv = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a].astype(float)
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a)).toarray()
    b, U = np.linalg.eigh(B); b = np.round(b, 8); V = np.kron(U, U)
    def pt2(X):
        return X.reshape(a, a, a, a).transpose(0, 3, 2, 1).reshape(M, M)
    F = np.zeros((M, M))
    for i in range(a):
        for j in range(a):
            F[i * a + j, j * a + i] = 1.0
    Phi = np.zeros(M)
    for i in range(a):
        Phi[i * a + i] = 1.0 / np.sqrt(a)
    Qs = np.outer(Phi, Phi)
    # fixed-mask projections in C basis and B basis
    Csum = np.add.outer(Cv, Cv).ravel(); Cdiff = (Cv[:, None] - Cv[None, :]).ravel()
    # row index (i1,i2): use Csum_flat
    maskCp = (Csum[:, None] == Csum[None, :])
    maskCm = (Cdiff[:, None] == Cdiff[None, :])
    bsum = np.add.outer(b, b).ravel(); bdiff = (b[:, None] - b[None, :]).ravel()
    maskBp = (bsum[:, None] == bsum[None, :])
    maskBm = (bdiff[:, None] == bdiff[None, :])
    def proj_plus(X):
        XC = maskCp * X
        XB = V.conj().T @ XC @ V
        XB = maskBp * XB
        return V @ XB @ V.conj().T
    def proj_minus(X):
        XC = maskCm * X
        XB = V.conj().T @ XC @ V
        XB = maskBm * XB
        return V @ XB @ V.conj().T
    ok = True
    # PT2(Qs)=F/a
    d_qs = float(np.linalg.norm(pt2(Qs) - F / a) / np.linalg.norm(F / a))
    # test random X in span{I,Qs}
    for alpha, beta in [(1.0, 0.0), (0.0, 1.0), (0.7, -0.3)]:
        X = alpha * np.eye(M) + beta * Qs
        Xm = proj_minus(X)
        Yp = proj_plus(pt2(X))
        d1 = float(np.linalg.norm(Xm - X) / np.linalg.norm(X))
        d2 = float(np.linalg.norm(Yp - pt2(X)) / np.linalg.norm(X))
        ok = ok and (d1 < 1e-12 and d2 < 1e-12)
        print(f'alpha={alpha} beta={beta}: T_- fix err={d1:.2e}, T_+ fix err={d2:.2e}')
    print('PT2(Qs)-F/a err', d_qs)
    ok = ok and (d_qs < 1e-12)
    print('PASS' if ok else 'FAIL', 'all')
    json.dump({'G6_edges': sorted([list(e) for e in G.edges()]), 'a': a,
               'PT2_Qs_minus_F_over_a': d_qs, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
