#!/usr/bin/env python3
"""Zb252：C_L 的简单谱-循环判据；在 N=6/N=7 条件 C 图上核对。"""
import json, sys, time
import numpy as np
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb252_spectral_cl_criterion.json'


def hplus_ops(N, edges):
    a = 1 << (N - 1); full = (1 << N) - 1
    C = np.zeros((a, a))
    for x in range(a):
        C[x, x] = sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
    B = np.zeros((a, a))
    for s in range(a):
        for i in range(N):
            t = s ^ (1 << i)
            r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
            B[r, s] += 1
    return C, B


def check(name, N, edges, t=0.731):
    t0 = time.time()
    C, B = hplus_ops(N, edges)
    H = C + t * B
    ev, U = np.linalg.eigh(H)
    eig_gap = float(np.min(np.diff(ev)))
    diffs = ev[:, None] - ev[None, :]
    diffs = diffs[~np.eye(len(ev), dtype=bool)]
    sd = np.sort(diffs)
    diff_gap = float(np.min(np.diff(sd)))
    X = C @ B - B @ C
    Y = U.T @ X @ U
    off = Y[~np.eye(len(ev), dtype=bool)]
    min_off = float(np.min(np.abs(off)))
    nnz = int(np.sum(np.abs(off) > 1e-8))
    row = dict(name=name, N=N, a=len(ev), t=t, eig_gap=eig_gap,
               diff_gap=diff_gap, min_off=min_off, off_nnz=nnz,
               off_total=int(off.size), seconds=round(time.time() - t0, 2))
    print(row, flush=True)
    return row


def main():
    n6_edges = [(0, 2), (1, 2), (1, 3), (1, 4), (2, 4), (3, 5)]
    n7_edges = [(0, 4), (0, 6), (1, 4), (2, 5), (2, 6), (3, 5), (4, 6)]
    rows = [check('N6_g0', 6, n6_edges), check('N7', 7, n7_edges)]
    ok = all(r['eig_gap'] > 1e-6 and r['diff_gap'] > 1e-9 and
             r['min_off'] > 1e-7 and r['off_nnz'] == r['off_total'] for r in rows)
    json.dump({'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
