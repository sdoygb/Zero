#!/usr/bin/env python3
"""Zb272：完全图 K_N 的置换对称子空间精确计算（N 偶，N≤24）。"""
import json, math
import numpy as np
from fractions import Fraction
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb272_complete_graph_symmetric.json'


def sym_arrays(N):
    s = N // 2 + 1
    E = np.zeros((s, N + 1))
    for k in range(s):
        if 2 * k < N:
            E[k, k] = E[k, N - k] = 1 / np.sqrt(2)
        else:
            E[k, k] = 1.0
    c = np.array([((N - 2 * k) ** 2 - N) / 2 for k in range(s)], float)
    Bf = np.zeros((N + 1, N + 1))
    for k in range(N):
        v = math.sqrt((k + 1) * (N - k)); Bf[k, k + 1] = Bf[k + 1, k] = v
    w = np.zeros(s)
    for k in range(s):
        w[k] = math.sqrt(math.comb(N, k) / (2 ** (N - 1) if 2 * k < N else 2 ** N))
    return c, E @ Bf @ E.T, w


def vinf_complete(N, pmax=120):
    c, B, w = sym_arrays(N); s = len(c)
    b, U = np.linalg.eigh(B); b = np.round(b, 8)
    M = s * s; V = np.kron(U, U)
    row1 = np.repeat(np.arange(s), s); row2 = np.tile(np.arange(s), s)
    Csum = np.add.outer(c, c).ravel(); maskC = (Csum[:, None] == Csum[None, :])
    Bsum = np.add.outer(b, b).ravel(); maskB = (Bsum[:, None] == Bsum[None, :])
    ECmask = ((c[row1][:, None] == c[row1][None, :]) &
              (c[row2][:, None] == c[row2][None, :]))
    Cvals = c[row1] * c[row2]
    u = np.kron(w, w); X = np.outer(u, u); Xprev = X; vals = []
    for p in range(1, pmax + 1):
        XC = maskC * X; XB = V.conj().T @ XC @ V; XB = maskB * XB
        X = V @ XB @ V.conj().T
        Y = ECmask * Xprev; YB = V.conj().T @ Y @ V; YB = maskB * YB
        YT = V @ YB @ V.conj().T
        vals.append(float(np.sum(Cvals * np.diag(X - YT)).real)); Xprev = X
    return vals


def main():
    rows = []; ok = True
    for N in [4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 30, 40]:
        vals = vinf_complete(N, 120)
        v = vals[-1]; fr = Fraction(v).limit_denominator(100000)
        rows.append(dict(N=N, Vinf=v, frac=str(fr), V_over_N3=v / N ** 3,
                         diff=abs(v - vals[-2])))
        print(N, f'V={v:.10f} frac={fr} V/N^3={v/N**3:.6f} diff={abs(v-vals[-2]):.2e}', flush=True)
        if abs(v - vals[-2]) > 1e-8: ok = False
    json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
