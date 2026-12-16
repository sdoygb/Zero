#!/usr/bin/env python3
"""Zb273：完全二部图 K_{n,n} 的对称子空间深极限（正确初态权 w）。"""
import json, math
import numpy as np
from fractions import Fraction
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb273_complete_bipartite_symmetric.json'


def sym_arrays_bip(n):
    labels = []
    for a in range(n + 1):
        for b in range(n + 1):
            if (a, b) <= (n - a, n - b):
                labels.append((a, b))
    s = len(labels); E = np.zeros((s, (n + 1) ** 2))
    for i, (a, b) in enumerate(labels):
        a2, b2 = n - a, n - b
        if (a, b) == (a2, b2):
            E[i, a * (n + 1) + b] = 1.0
        else:
            E[i, a * (n + 1) + b] = E[i, a2 * (n + 1) + b2] = 1 / np.sqrt(2)
    c = np.array([(n - 2 * a) * (n - 2 * b) for (a, b) in labels], float)
    Bf = np.zeros(((n + 1) ** 2, (n + 1) ** 2))
    for a in range(n + 1):
        for b in range(n + 1):
            i = a * (n + 1) + b
            if a + 1 <= n:
                v = math.sqrt((a + 1) * (n - a)); j = (a + 1) * (n + 1) + b
                Bf[i, j] = Bf[j, i] = v
            if b + 1 <= n:
                v = math.sqrt((b + 1) * (n - b)); j = a * (n + 1) + b + 1
                Bf[i, j] = Bf[j, i] = v
    N = 2 * n; w = np.zeros(s)
    for i, (a, b) in enumerate(labels):
        if (a, b) == (n - a, n - b):
            w[i] = math.sqrt(math.comb(n, a) * math.comb(n, b) / 2 ** N)
        else:
            w[i] = math.sqrt(math.comb(n, a) * math.comb(n, b) / 2 ** (N - 1))
    return c, E @ Bf @ E.T, w


def vinf_bip(n, pmax=120):
    c, B, w = sym_arrays_bip(n); s = len(c)
    b, U = np.linalg.eigh(B); b = np.round(b, 8)
    M = s * s; V = np.kron(U, U)
    r1 = np.repeat(np.arange(s), s); r2 = np.tile(np.arange(s), s)
    Cs = np.add.outer(c, c).ravel(); mC = (Cs[:, None] == Cs[None, :])
    Bs = np.add.outer(b, b).ravel(); mB = (Bs[:, None] == Bs[None, :])
    EC = ((c[r1][:, None] == c[r1][None, :]) & (c[r2][:, None] == c[r2][None, :]))
    Cvals = c[r1] * c[r2]
    u = np.kron(w, w); X = np.outer(u, u); Xp = X; vals = []
    for p in range(1, pmax + 1):
        XC = mC * X; XB = V.conj().T @ XC @ V; XB = mB * XB; X = V @ XB @ V.conj().T
        Y = EC * Xp; YB = V.conj().T @ Y @ V; YB = mB * YB; YT = V @ YB @ V.conj().T
        vals.append(float(np.sum(Cvals * np.diag(X - YT)).real)); Xp = X
    return vals


def main():
    rows = []; ok = True
    for n in [2, 3, 4, 5, 6]:
        vals = vinf_bip(n, 120); v = vals[-1]; N = 2 * n
        fr = Fraction(v).limit_denominator(100000)
        rows.append(dict(n=n, N=N, s=len(sym_arrays_bip(n)[0]), Vinf=v, frac=str(fr),
                         V_over_N2=v / N ** 2, diff=abs(v - vals[-2])))
        print(f'n={n} N={N} s={len(sym_arrays_bip(n)[0])} V={v:.10f} frac={fr} '
              f'V/N^2={v/N**2:.5f} diff={abs(v-vals[-2]):.2e}', flush=True)
        if abs(v - vals[-2]) > 1e-8: ok = False
    json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
