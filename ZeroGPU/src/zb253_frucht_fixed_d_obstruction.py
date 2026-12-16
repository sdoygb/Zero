#!/usr/bin/env python3
"""Zb253：Frucht 图（N=12,D=3）上简单谱-循环判据的谱与核障碍核对。"""
import json, time
import numpy as np
import networkx as nx
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb253_frucht_fixed_d_obstruction.json'

def main():
    N = 12; G = nx.frucht_graph(); a = 1 << (N - 1); full = (1 << N) - 1
    edges = sorted(G.edges())
    C = np.diag([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
                 for x in range(a)]).astype(np.float64)
    B = np.zeros((a, a))
    for s in range(a):
        for i in range(N):
            t = s ^ (1 << i)
            r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
            B[r, s] += 1
    t = 0.731; H = C + t * B
    ev, U = np.linalg.eigh(H)
    eig_gap = float(np.min(np.diff(ev)))
    diffs = (ev[:, None] - ev[None, :])[~np.eye(a, dtype=bool)]
    diff_gap = float(np.min(np.diff(np.sort(diffs))))
    X = C @ B - B @ C
    Y = U.T @ X @ U
    off = Y[~np.eye(a, dtype=bool)]
    zeros = int(np.sum(np.abs(off) < 1e-8))
    # kernel dimension from Hermitian iX (X is real skew-symmetric)
    evX = np.linalg.eigvalsh(1j * X)
    null_dim = int(np.sum(np.abs(evX) < 1e-8))
    rows = []
    for c in [0.0, 0.37, 2.7]:
        Xc = C + c * B
        Yc = U.T @ Xc @ U
        offc = Yc[~np.eye(a, dtype=bool)]
        rows.append(dict(c=c, zero_off=int(np.sum(np.abs(offc) < 1e-8)),
                         min_off=float(np.min(np.abs(offc)))))
    out = dict(N=N, D=3, a=a, m=G.number_of_edges(), edges=edges,
               eig_gap=eig_gap, diff_gap=diff_gap, comm_zero_off=zeros,
               comm_min_off=float(np.min(np.abs(off))), comm_null_dim=null_dim,
               linear_combos=rows, ok=(eig_gap > 1e-6 and diff_gap > 1e-13 and null_dim >= 1))
    json.dump(out, open(OUT, 'w'), indent=1)
    print('a', a, 'eig_gap', eig_gap, 'diff_gap', diff_gap)
    print('commutator off zeros', zeros, 'min_off', np.min(np.abs(off)), 'null_dim', null_dim)
    for r in rows: print('combo', r)
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
