#!/usr/bin/env python3
"""Zb258：部分转置把 Zb244 固定点 X*_minus 映到 Zb253 固定点 X*_plus=(I+F)/(a(a+1))。

在 N=6 条件 C 图（a=32）上数值核对：
PT2(X*_minus)=X*_plus；Tr C⊗2 两者相等；T_ind 的迹项相等。
"""
import json, sys
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb258_pt_reconcile.json'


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
    row_i1 = np.repeat(np.arange(a), a); row_i2 = np.tile(np.arange(a), a)
    Cvals = Cv[row_i1] * Cv[row_i2]
    # F and Xplus
    F = np.zeros((M, M))
    for i in range(a):
        for j in range(a):
            F[i * a + j, j * a + i] = 1.0
    Xplus = (np.eye(M) + F) / (a * (a + 1))
    # Qs = |Phi><Phi|, Phi = vec(I)/sqrt(a)
    Phi = np.zeros(M)
    for i in range(a):
        Phi[i * a + i] = 1.0 / np.sqrt(a)
    Qs = np.outer(Phi, Phi)
    Xminus = np.eye(M) / (a * (a + 1)) + Qs / (a + 1)
    # partial transpose on second copy: X[i1,i4;i3,i2] = X[i1,i2;i3,i4]
    def pt2(X):
        T = X.reshape(a, a, a, a).transpose(0, 3, 2, 1)
        return T.reshape(M, M)
    PT = pt2(Xminus)
    d1 = float(np.linalg.norm(PT - Xplus) / np.linalg.norm(Xplus))
    # C^+=C⊗I+I⊗C mask plus
    Csum = np.add.outer(Cv, Cv).ravel(); maskC = (Csum[:, None] == Csum[None, :])
    Bsum = np.add.outer(b, b).ravel(); maskB = (Bsum[:, None] == Bsum[None, :])
    ECmask = ((Cv[row_i1][:, None] == Cv[row_i1][None, :]) &
              (Cv[row_i2][:, None] == Cv[row_i2][None, :]))
    def trC(Y):
        return float(np.sum(Cvals * np.diag(Y)).real)
    def Tind(Y):
        YE = ECmask * Y
        YB = V.conj().T @ YE @ V
        YB = maskB * YB
        return V @ YB @ V.conj().T
    t1p = trC(Xplus); t1m = trC(Xminus)
    t2p = trC(Tind(Xplus)); t2m = trC(Tind(Xminus))
    dTind = float(np.linalg.norm(Tind(Xplus) - pt2(Tind(Xminus))) / np.linalg.norm(Tind(Xplus)))
    print('PT2(Xminus)=Xplus rel err', d1)
    print('TrC2Xplus', t1p, 'TrC2Xminus', t1m)
    print('TrC2TindXplus', t2p, 'TrC2TindXminus', t2m)
    print('Tind_PT2_diff (not claimed to vanish)', dTind)
    ok = (d1 < 1e-12 and abs(t1p - t1m) < 1e-12 and abs(t2p - t2m) < 1e-10)
    out = {'G6_edges': sorted([list(e) for e in G.edges()]),
           'a': a, 'PT2_Xminus_err': d1, 'trC2_Xplus': t1p, 'trC2_Xminus': t1m,
           'trC2_Tind_Xplus': t2p, 'trC2_Tind_Xminus': t2m,
           'Tind_PT2_err': dTind, 'Vinf': t1p - t2p, 'ok': bool(ok)}
    print('Vinf', t1p - t2p)
    print('PASS' if ok else 'FAIL', 'all')
    json.dump(out, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
