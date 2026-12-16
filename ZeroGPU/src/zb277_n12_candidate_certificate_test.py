#!/usr/bin/env python3
"""Zb277：N=12,D=4 候选图的残差界证书检验。"""
import json, time
import numpy as np
import mpmath as mp
mp.mp.dps = 80
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb277_n12_candidate_certificate_test.json'
EDGES = [(0,3),(0,5),(0,6),(0,11),(1,4),(1,5),(1,8),(1,10),(2,3),(2,4),(2,6),(2,8),
         (3,4),(3,6),(4,9),(5,7),(5,9),(6,11),(7,9),(7,10),(7,11),(8,9),(8,10),(10,11)]

def build(N, edges):
    a = 1 << (N - 1); full = (1 << N) - 1
    C = np.array([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
                  for x in range(a)], dtype=np.int64)
    Bcols = [[] for _ in range(a)]
    for s in range(a):
        for i in range(N):
            t = s ^ (1 << i); r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
            Bcols[s].append(r)
    return C, Bcols

def main():
    t0 = time.time(); N = 12; edges = sorted(EDGES); a = 1 << (N - 1)
    C, Bcols = build(N, edges)
    Cmat = np.diag(C.astype(float))
    Bmat = np.zeros((a, a))
    for s in range(a):
        for r in Bcols[s]: Bmat[r, s] += 1
    t = 2.0
    H = Cmat + t * Bmat
    ev, U = np.linalg.eigh(H)  # columns approximate eigenvectors
    # residual bounds in 80-digit precision
    tt = mp.mpf(2)
    errs = []
    for k in range(a):
        v = [mp.mpf(float(U[j, k])) for j in range(a)]
        lam = mp.mpf(float(ev[k]))
        ss = mp.mpf(0)
        # precompute Bv via adjacency
        Bv = [mp.mpf(0)] * a
        for s in range(a):
            vs = v[s]
            for r in Bcols[s]:
                Bv[r] += vs
        for j in range(a):
            rj = C[j] * v[j] + tt * Bv[j] - lam * v[j]
            ss += rj * rj
        nr = mp.sqrt(ss)
        errs.append(nr)
    maxerr = max(errs)
    margin = mp.mpf('1e-60')
    E = [e + margin for e in errs]
    # simple spectrum via disjoint eigenvalue intervals
    centers = [mp.mpf(float(x)) for x in ev]
    order = sorted(range(a), key=lambda i: centers[i])
    eig_sep_ok = True; min_eig_gap_cert = None
    for k in range(a - 1):
        i, j = order[k], order[k + 1]
        gap = (centers[j] - E[j]) - (centers[i] + E[i])
        if min_eig_gap_cert is None or gap < min_eig_gap_cert: min_eig_gap_cert = gap
        if gap <= 0: eig_sep_ok = False
    # difference intervals disjoint
    # build arrays of (center, error) for ordered pairs i!=j
    dc = np.empty(a * (a - 1)); de = np.empty(a * (a - 1))
    idx = 0
    for i in range(a):
        for j in range(a):
            if i == j: continue
            dc[idx] = float(ev[i] - ev[j]); de[idx] = float(E[i] + E[j]); idx += 1
    lo = dc - de; hi = dc + de
    ord2 = np.argsort(lo)
    lo_s = lo[ord2]; hi_s = hi[ord2]
    diff_ok = bool(np.all(lo_s[1:] > hi_s[:-1]))
    min_diff_margin = float(np.min(lo_s[1:] - hi_s[:-1]))
    # eigenvector angle bounds
    delta = np.empty(a)
    for i in range(a):
        best = None
        for j in range(a):
            if j == i: continue
            d = abs(mp.mpf(float(ev[i])) - mp.mpf(float(ev[j]))) - E[i] - E[j]
            if best is None or d < best: best = d
        delta[i] = float(best)
    angle = np.array([float(3 * E[i] / delta[i]) for i in range(a)])
    max_angle = float(angle.max())
    # X entries: X = C (c=0)
    X = Cmat
    Y = U.T @ X @ U
    off = Y[~np.eye(a, dtype=bool)]
    min_off = float(np.min(np.abs(off)))
    normX = 24.0  # ||C||_2 <= m = 24
    entry_err = normX * 2.0 * max_angle + 1e-10
    entries_ok = bool(min_off > entry_err)
    out = dict(N=N, D=4, a=a, t=t, max_residual=float(maxerr),
               eig_sep_ok=bool(eig_sep_ok), min_eig_gap_cert=float(min_eig_gap_cert),
               diff_ok=diff_ok, min_diff_margin=min_diff_margin,
               max_angle_bound=max_angle, min_off=min_off,
               entry_err_bound=entry_err, entries_ok=entries_ok,
               ok=bool(eig_sep_ok and diff_ok and entries_ok), seconds=round(time.time() - t0, 1))
    json.dump(out, open(OUT, 'w'), indent=1)
    print(out)
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
