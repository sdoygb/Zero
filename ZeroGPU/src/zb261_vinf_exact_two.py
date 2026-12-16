#!/usr/bin/env python3
"""Zb261：两张固定 D=4 C_L 图(N=10,11)的 V∞ 与 avg 项精确数值。"""
import json, time
import numpy as np
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb261_vinf_exact_two.json'
GRAPHS = [
    (10, 20, [(0,2),(0,3),(0,4),(0,9),(1,2),(1,6),(1,7),(1,8),(2,6),(2,7),
              (3,5),(3,8),(3,9),(4,5),(4,7),(4,8),(5,7),(5,9),(6,8),(6,9)]),
    (11, 22, [(0,1),(0,2),(0,3),(0,7),(1,2),(1,9),(1,10),(2,5),(2,7),(3,5),(3,9),(3,10),
              (4,6),(4,7),(4,8),(4,9),(5,6),(5,10),(6,8),(6,9),(7,8),(8,10)]),
]

def vinf_one(N, m, edges):
    t0 = time.time(); a = 1 << (N - 1); full = (1 << N) - 1; edges = sorted(edges)
    c = np.array([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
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
    return dict(N=N, D=4, m=m, a=a, avg=avg, vinf=vinf, bound=bound,
                recon_err=rec_err, seconds=round(time.time() - t0, 2))

def main():
    rows = [vinf_one(N, m, e) for N, m, e in GRAPHS]
    ok = all(r['recon_err'] < 1e-10 and r['vinf'] > 0 and r['vinf'] < r['bound'] for r in rows)
    json.dump({'rows': rows, 'ok': ok},
              open(OUT, 'w'), indent=1)
    for r in rows: print(r)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
