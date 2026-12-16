#!/usr/bin/env python3
"""Zb245：N=6 全部 8 张条件 C 图的模 1009 精确 C_L 证书。"""
import json, time, hashlib
import numpy as np
import networkx as nx
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb245_exact_cl_n6.json'
P = 1009


def hplus_integer_ops(N, G):
    edges = sorted(G.edges())
    M = 1 << N; full = M - 1
    a = 1 << (N - 1)
    # H+ complement-pair basis: representatives 0..2^{N-1}-1 (top bit 0)
    Cdiag = np.array([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
                      for x in range(a)], dtype=np.int64)
    C = np.diag(Cdiag)
    B = np.zeros((a, a), dtype=np.int64)
    for s in range(a):
        for i in range(N):
            t = s ^ (1 << i)
            r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
            B[r, s] += 1
    # B 已是 H+ 互补对基下的整数矩阵，行和 N
    return C, B


def exact_mod_dim(C, B, seed=1, maxit=4000):
    a = C.shape[0]; dim = a * a
    Cm = (C % P).astype(np.int64); Bm = (B % P).astype(np.int64); I = np.eye(a, dtype=np.int64)
    rows = np.zeros((0, dim), dtype=np.int64); pivots = []

    def add(mat):
        nonlocal rows, pivots
        v = mat.reshape(-1).copy() % P
        if len(pivots):
            v = (v - (v[pivots] @ rows)) % P
        nz = np.nonzero(v)[0]
        if len(nz) == 0:
            return False
        pv = int(nz[0]); inv = pow(int(v[pv]), -1, P); v = (v * inv) % P
        if len(pivots):
            rows = (rows - np.outer(rows[:, pv], v)) % P
        rows = np.vstack([rows, v]); pivots.append(pv)
        return True

    add(I); add(Cm); add(Bm)
    rng = np.random.default_rng(seed); it = 0
    while len(pivots) < dim and it < maxit:
        it += 1
        k = len(pivots)
        c1 = rng.integers(0, P, size=k); c2 = rng.integers(0, P, size=k)
        X = (c1 @ rows).reshape(a, a) % P
        Y = (c2 @ rows).reshape(a, a) % P
        Z = (X @ Y - Y @ X) % P
        add(Z)
    return len(pivots), it, rows, pivots


def main():
    N = 6
    async_graphs = []
    for G in nx.graph_atlas_g():
        if G.number_of_nodes() == N and nx.is_connected(G):
            aut = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
            if aut == 1:
                async_graphs.append(G)
    assert len(async_graphs) == 8, len(async_graphs)
    out = {'rows': [], 'ok': True, 'P': P, 'N': N, 'a': 32, 'target_dim': 1024}
    for idx, G in enumerate(async_graphs):
        t0 = time.time()
        C, B = hplus_integer_ops(N, G)
        trC = int(np.trace(C)); trB = int(np.trace(B))
        dim_seen = 0; iters = 0; seed_used = None; h = None
        for seed in range(1, 9):
            d, it, rows, pivots = exact_mod_dim(C, B, seed=seed)
            if d == 1024:
                dim_seen = d; iters = it; seed_used = seed
                h = hashlib.sha256(rows.astype(np.int32).tobytes()).hexdigest()[:16]
                break
        ok = (dim_seen == 1024 and trC == 0 and trB == 0)
        out['rows'].append(dict(index=idx, edges=sorted(G.edges()), m=G.number_of_edges(),
                                traceC=trC, traceB=trB, dim=dim_seen, iterations=iters,
                                seed=seed_used, hash=h, seconds=round(time.time() - t0, 1)))
        print(f'graph {idx}: m={G.number_of_edges()} dim={dim_seen} it={iters} seed={seed_used} '
              f'trC={trC} trB={trB} t={time.time()-t0:.1f}s hash={h}', flush=True)
        if not ok:
            out['ok'] = False
    json.dump(out, open(OUT, 'w'), indent=1)
    print('rows', len(out['rows']), 'ok=', out['ok'])
    print('PASS' if out['ok'] else 'FAIL')


if __name__ == '__main__':
    main()
