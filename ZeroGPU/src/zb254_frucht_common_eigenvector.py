#!/usr/bin/env python3
"""Zb254：Frucht 图 (N=12,D=3) 的 C 与 B 有公共本征向量，故 C_L 不成立。"""
import json, numpy as np, networkx as nx
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb254_frucht_common_eigenvector.json'

def main():
    N = 12; G = nx.frucht_graph(); a = 1 << (N - 1); full = (1 << N) - 1
    edges = sorted(G.edges())
    C = np.array([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
                  for x in range(a)], dtype=np.int64)
    idx = np.where(C == -2)[0]; pos = {int(x): i for i, x in enumerate(idx)}
    M = np.zeros((a, len(idx)), dtype=np.int64)
    for s in idx:
        for i in range(N):
            t = int(s) ^ (1 << i); r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
            M[r, pos[int(s)]] += 1
    U, sv, Vt = np.linalg.svd(M.astype(float), full_matrices=False)
    v = Vt[-1]
    resB = float(np.linalg.norm(M @ v)); resC = float(np.linalg.norm(C[idx] * v + 2 * v))
    # exact rank mod p of B columns idx
    p = 1009; A = (M % p).astype(np.int64); rows, cols = A.shape; rank = 0
    for c in range(cols):
        pr = None
        for r in range(rank, rows):
            if A[r, c] % p: pr = r; break
        if pr is None: continue
        if pr != rank: A[[rank, pr]] = A[[pr, rank]]
        inv = pow(int(A[rank, c]), p - 2, p); A[rank] = (A[rank] * inv) % p
        for r in np.where(A[:, c] % p)[0]:
            if r != rank: A[r] = (A[r] - A[r, c] * A[rank]) % p
        rank += 1
    out = dict(N=N, D=3, a=a, m=G.number_of_edges(), C_minus2_dim=len(idx),
               B_block_rank_mod_p=rank, p=p, nullity=len(idx)-rank,
               min_singular=float(sv[-1]), resB=resB, resC=resC,
               ok=(len(idx) == 370 and rank == 369 and resB < 1e-10 and resC < 1e-10))
    json.dump(out, open(OUT, 'w'), indent=1)
    print(out)
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
