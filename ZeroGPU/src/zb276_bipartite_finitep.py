#!/usr/bin/env python3
"""Zb276：完全二部图 K_{n,n} 在 p=ceil(log2 N) 倍数处的 V_p/V∞。"""
import json, math, sys
import numpy as np
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from zb273_complete_bipartite_symmetric import sym_arrays_bip
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb276_bipartite_finitep.json'


def vals_bip(n, ps):
    c, B, w = sym_arrays_bip(n); s = len(c)
    b, U = np.linalg.eigh(B); b = np.round(b, 8)
    M = s * s; V = np.kron(U, U)
    r1 = np.repeat(np.arange(s), s); r2 = np.tile(np.arange(s), s)
    Cs = np.add.outer(c, c).ravel(); mC = (Cs[:, None] == Cs[None, :])
    Bs = np.add.outer(b, b).ravel(); mB = (Bs[:, None] == Bs[None, :])
    EC = ((c[r1][:, None] == c[r1][None, :]) & (c[r2][:, None] == c[r2][None, :]))
    Cvals = c[r1] * c[r2]
    u = np.kron(w, w); X = np.outer(u, u); Xp = X; out = {}
    for p in range(1, max(ps) + 1):
        XC = mC * X; XB = V.conj().T @ XC @ V; XB = mB * XB; X = V @ XB @ V.conj().T
        Y = EC * Xp; YB = V.conj().T @ Y @ V; YB = mB * YB; YT = V @ YB @ V.conj().T
        vp = float(np.sum(Cvals * np.diag(X - YT)).real)
        if p in ps: out[p] = vp
        Xp = X
    return out


def main():
    rows = []; ok = True
    for n in [2, 3, 4, 5, 6]:
        N = 2 * n; p1 = math.ceil(math.log2(N)); p2 = 2 * p1; p3 = 3 * p1
        ps = sorted(set([p1, p2, p3, 120]))
        out = vals_bip(n, ps); V = out[120]
        row = dict(n=n, N=N, p1=p1, p2=p2, p3=p3, Vp1=out[p1], Vp2=out[p2],
                   Vp3=out[p3], Vinf=V, r1=out[p1] / V, r2=out[p2] / V, r3=out[p3] / V)
        rows.append(row)
        print(f'n={n} N={N} p={p1},{p2},{p3} r1={row["r1"]:.4f} r2={row["r2"]:.4f} r3={row["r3"]:.4f}',
              flush=True)
        if not (abs(row['r2'] - 1) < 0.04 and abs(row['r3'] - 1) < 0.01):
            ok = False
    json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
