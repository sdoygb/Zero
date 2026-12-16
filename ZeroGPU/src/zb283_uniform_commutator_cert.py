#!/usr/bin/env python3
"""Zb283：三张固定 D=4 C_L 图的统一 X=[C,B] 残差界证书（行和范数界）。"""
import json, time
import numpy as np
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb283_uniform_commutator_cert.json'
BASE = '/Users/oygb/Downloads/Zero/ZeroGPU/results/'
CASES = [
    ('N10', 10, 20, 0.731, 'zb257_candidate_verified.json',
     [(0,2),(0,3),(0,4),(0,9),(1,2),(1,6),(1,7),(1,8),(2,6),(2,7),(3,5),(3,8),(3,9),(4,5),(4,7),(4,8),(5,7),(5,9),(6,8),(6,9)]),
    ('N11', 11, 22, 2.0, 'zb259_candidate_n11_verified.json',
     [(0,1),(0,2),(0,3),(0,7),(1,2),(1,9),(1,10),(2,5),(2,7),(3,5),(3,9),(3,10),(4,6),(4,7),(4,8),(4,9),(5,6),(5,10),(6,8),(6,9),(7,8),(8,10)]),
    ('N12', 12, 24, 2.0, 'zb277_n12_candidate_certificate_test.json',
     [(0,3),(0,5),(0,6),(0,11),(1,4),(1,5),(1,8),(1,10),(2,3),(2,4),(2,6),(2,8),(3,4),(3,6),(4,9),(5,7),(5,9),(6,11),(7,9),(7,10),(7,11),(8,9),(8,10),(10,11)]),
]

def main():
    rows = []; ok = True
    for name, N, m, tv, ref, edges in CASES:
        t0 = time.time(); a = 1 << (N - 1); full = (1 << N) - 1
        edges = sorted(edges)
        c = np.array([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
                      for x in range(a)], dtype=np.int64)
        B = np.zeros((a, a), dtype=np.int64)
        for s in range(a):
            for i in range(N):
                t = s ^ (1 << i); r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
                B[r, s] += 1
        X = (c[:, None] - c[None, :]) * B
        norm_bound = int(np.max(np.sum(np.abs(X), axis=1)))
        H = np.diag(c.astype(float)) + tv * B.astype(float)
        ev, U = np.linalg.eigh(H)
        Y = U.T @ X.astype(float) @ U
        off = np.abs(Y[~np.eye(a, dtype=bool)]); min_off = float(off.min())
        prev = json.load(open(BASE + ref))
        entry_err = norm_bound * 2.0 * prev['max_angle_bound'] + 1e-10
        good = bool(prev['eig_sep_ok'] and prev['diff_ok'] and min_off > entry_err)
        ok = ok and good
        row = dict(name=name, N=N, D=4, m=m, a=a, t=tv, norm_bound=norm_bound,
                   max_residual=prev['max_residual'], eig_sep_ok=prev['eig_sep_ok'],
                   min_eig_gap_cert=prev['min_eig_gap_cert'], diff_ok=prev['diff_ok'],
                   min_diff_margin=prev['min_diff_margin'], max_angle_bound=prev['max_angle_bound'],
                   min_off=min_off, entry_err_bound=entry_err, entries_ok=min_off > entry_err,
                   ok=good, seconds=round(time.time() - t0, 2))
        rows.append(row); print(row, flush=True)
    json.dump({'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
