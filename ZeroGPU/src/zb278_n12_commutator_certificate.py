#!/usr/bin/env python3
"""Zb278：N=12,D=4 候选图用 X=[C,B] 的残差界证书（Zb252 判据）。"""
import json, time
import numpy as np
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb278_n12_commutator_certificate.json'
SRC = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb277_n12_candidate_certificate_test.json'
EDGES = [(0,3),(0,5),(0,6),(0,11),(1,4),(1,5),(1,8),(1,10),(2,3),(2,4),(2,6),(2,8),
         (3,4),(3,6),(4,9),(5,7),(5,9),(6,11),(7,9),(7,10),(7,11),(8,9),(8,10),(10,11)]

def main():
    t0 = time.time(); N = 12; a = 1 << (N - 1); full = (1 << N) - 1
    prev = json.load(open(SRC))
    edges = sorted(EDGES)
    cvec = np.array([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
                     for x in range(a)], dtype=np.int64)
    C = np.diag(cvec.astype(float)).astype(np.int64)
    B = np.zeros((a, a), dtype=np.int64)
    for s in range(a):
        for i in range(N):
            t = s ^ (1 << i); r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
            B[r, s] += 1
    X = C @ B - B @ C
    # X is skew-symmetric; max |row sum| is a spectral norm bound.
    norm_bound = int(np.max(np.sum(np.abs(X), axis=1)))
    H = C.astype(float) + 2.0 * B.astype(float)
    ev, U = np.linalg.eigh(H)
    Y = U.T @ X.astype(float) @ U
    off = np.abs(Y[~np.eye(a, dtype=bool)])
    min_off = float(off.min())
    entry_err = norm_bound * 2.0 * prev['max_angle_bound'] + 1e-10
    entries_ok = bool(min_off > entry_err)
    ok = bool(prev['eig_sep_ok'] and prev['diff_ok'] and entries_ok)
    out = dict(N=N, D=4, a=a, t=2.0, X='[C,B]', norm_bound=norm_bound,
               max_residual=prev['max_residual'], eig_sep_ok=prev['eig_sep_ok'],
               min_eig_gap_cert=prev['min_eig_gap_cert'], diff_ok=prev['diff_ok'],
               min_diff_margin=prev['min_diff_margin'], max_angle_bound=prev['max_angle_bound'],
               min_off=min_off, entry_err_bound=entry_err, entries_ok=entries_ok,
               ok=ok, seconds=round(time.time() - t0, 2))
    json.dump(out, open(OUT, 'w'), indent=1)
    print(out)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
