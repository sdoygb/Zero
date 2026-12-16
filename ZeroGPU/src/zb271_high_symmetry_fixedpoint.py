#!/usr/bin/env python3
"""Zb271：高对称低直径正则图（K6、K_{3,3}）的双拷贝固定点 V_p 数值。"""
import json, sys, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb271_high_symmetry_fixedpoint.json'


def arrays(N, G):
    d = 1 << N; a = d // 2; mask = d - 1
    Cv = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a].astype(float)
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a)).toarray()
    b, U = np.linalg.eigh(B); b = np.round(b, 8)
    return Cv, B, b, U, a


def run(N, G, pmax=40):
    Cv, B, b, U, a = arrays(N, G)
    M = a * a
    V = np.kron(U, U)
    row_i1 = np.repeat(np.arange(a), a); row_i2 = np.tile(np.arange(a), a)
    Csum = np.add.outer(Cv, Cv).ravel()
    maskC = (Csum[:, None] == Csum[None, :])
    Bsum = np.add.outer(b, b).ravel()
    maskB = (Bsum[:, None] == Bsum[None, :])
    ECmask = ((Cv[row_i1][:, None] == Cv[row_i1][None, :]) &
              (Cv[row_i2][:, None] == Cv[row_i2][None, :]))
    Cvals = (Cv[row_i1] * Cv[row_i2])
    X = np.ones((M, M), complex) / (a * a)
    Xprev = X
    vals = []
    t0 = time.time()
    for p in range(1, pmax + 1):
        XC = maskC * X
        XB = V.conj().T @ XC @ V
        XB = maskB * XB
        X = V @ XB @ V.conj().T
        Y = ECmask * Xprev
        YB = V.conj().T @ Y @ V
        YB = maskB * YB
        YT = V @ YB @ V.conj().T
        vp = float(np.sum(Cvals * np.diag(X - YT)).real)
        vals.append(vp)
        if p in (10, 20, 30, 40):
            print(f'p={p} V={vp:.8f} t={time.time()-t0:.1f}s', flush=True)
        Xprev = X
    return vals


def main():
    rows = []; ok = True
    for name, G in [('K6', nx.complete_graph(6)), ('K33', nx.complete_bipartite_graph(3, 3))]:
        t0 = time.time(); vals = run(6, G, 40)
        rows.append(dict(name=name, edges=sorted([list(e) for e in G.edges()]),
                         V10=vals[9], V20=vals[19], V30=vals[29], V40=vals[39],
                         tail=vals[30:]))
        print(name, 'edges', len(G.edges()), 'V40', round(vals[-1], 8), 't', round(time.time()-t0, 1))
        if not np.isfinite(vals[-1]): ok = False
    json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
