#!/usr/bin/env python3
"""Zb275：完全图 K_N 在 p=ceil(log2 N) 倍数处的 V_p 与 V∞ 比较。"""
import json, math, sys
import numpy as np
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from zb272_complete_graph_symmetric import sym_arrays
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb275_complete_finitep.json'


def vals_complete(N, ps):
    c, B, w = sym_arrays(N); s = len(c)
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
    for N in [4, 6, 8, 10, 12, 16, 20, 24, 30, 40]:
        p1 = math.ceil(math.log2(N)); p2 = 2 * p1; p3 = 3 * p1
        ps = sorted(set([p1, p2, p3, 120]))
        out = vals_complete(N, ps)
        Vinf = out[120]
        row = dict(N=N, p1=p1, p2=p2, p3=p3, Vp1=out[p1], Vp2=out[p2],
                   Vp3=out[p3], Vinf=Vinf, r1=out[p1] / Vinf, r2=out[p2] / Vinf,
                   r3=out[p3] / Vinf)
        rows.append(row)
        print(f'N={N} logceil={p1} Vp1/Vinf={row["r1"]:.5f} Vp2/Vinf={row["r2"]:.5f} '
              f'Vp3/Vinf={row["r3"]:.5f}', flush=True)
        if not (abs(row['r2'] - 1) < 0.02 and abs(row['r3'] - 1) < 0.005):
            ok = False
    json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
