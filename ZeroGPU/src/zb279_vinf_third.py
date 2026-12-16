#!/usr/bin/env python3
"""Zb279：N=12,D=4 C_L 图的 V∞ 精确值（avg 项 Fourier 块求和）。"""
import json, time
import numpy as np
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb279_vinf_third.json'
N = 12; m = 24; a = 1 << (N - 1); full = (1 << N) - 1
EDGES = sorted([(0,3),(0,5),(0,6),(0,11),(1,4),(1,5),(1,8),(1,10),(2,3),(2,4),(2,6),(2,8),
                (3,4),(3,6),(4,9),(5,7),(5,9),(6,11),(7,9),(7,10),(7,11),(8,9),(8,10),(10,11)])

def main():
    t0 = time.time()
    c = np.array([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in EDGES)
                  for x in range(a)], dtype=float)
    C = np.diag(c); B = np.zeros((a, a))
    for s in range(a):
        for i in range(N):
            t = s ^ (1 << i); r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
            B[r, s] += 1
    w, V = np.linalg.eigh(B); Cp = V.T @ C @ V
    diffs = np.round(w[:, None] - w[None, :]).astype(int)
    blocks = [np.where(c == v)[0] for v in np.unique(c)]
    avg = 0.0; recon = np.zeros((a, a))
    for d in np.unique(diffs):
        Ad = V @ ((diffs == d) * Cp) @ V.T; recon += Ad
        for idx in blocks:
            sub = Ad[np.ix_(idx, idx)]; avg += float(np.sum(np.abs(sub) ** 2))
    rec_err = float(np.max(np.abs(recon - C)))
    bound = 2 * m / (2 ** N + 2); vinf = bound - avg / (a * (a + 1))
    out = dict(N=N, D=4, m=m, a=a, avg=avg, bound=bound, vinf=vinf,
               ratio_to_N2=vinf / (N * N), recon_err=rec_err,
               seconds=round(time.time() - t0, 2),
               ok=(rec_err < 1e-10 and 0 < vinf < bound))
    json.dump(out, open(OUT, 'w'), indent=1)
    print(out); print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
