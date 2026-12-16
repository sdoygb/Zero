#!/usr/bin/env python3
"""Zb284：N=13,D=4 随机图样本的 [C,B] 判据余量扫描。"""
import json, time
import numpy as np
import networkx as nx
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb284_n13_search.json'
N = 13; D = 4; a = 1 << (N - 1); full = (1 << N) - 1

def main():
    rows = []; t0 = time.time()
    for seed in range(1, 8):
        G = nx.random_regular_graph(D, N, seed=seed)
        edges = sorted(G.edges())
        c = np.array([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
                      for x in range(a)], dtype=np.int64)
        B = np.zeros((a, a), dtype=np.int8)
        for s in range(a):
            for i in range(N):
                t = s ^ (1 << i); r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
                B[r, s] += 1
        X = (c[:, None] - c[None, :]) * B.astype(np.int64)
        norm = int(np.max(np.sum(np.abs(X), axis=1)))
        H = np.diag(c.astype(float)) + 2.0 * B.astype(float)
        ev, U = np.linalg.eigh(H); eg = float(np.min(np.diff(ev)))
        Y = U.T @ X.astype(float) @ U
        off = np.abs(Y[~np.eye(a, dtype=bool)]); mn = float(off.min())
        err_est = norm * 2 * 3 * 5e-14 / norm if False else norm * 2 * 3 * 5e-14 / eg + 1e-10
        rows.append(dict(seed=seed, norm_bound=norm, eig_gap=eg, min_off=mn,
                         err_est=err_est, ratio_est=mn / err_est,
                         connected=bool(nx.is_connected(G)), n_edges=G.number_of_edges()))
        print(rows[-1], flush=True)
    ok = all(r['connected'] and r['n_edges'] == N * D // 2 for r in rows)
    json.dump({'rows': rows, 'ok': ok, 'seconds': round(time.time() - t0, 1)},
              open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
