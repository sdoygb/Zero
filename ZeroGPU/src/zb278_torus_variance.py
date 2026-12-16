#!/usr/bin/env python3
"""Zb278：2D 环面 n×n（D=4，N=n^2）在 p=30 的方差（FWT 混合）。"""
import json, sys, time
import numpy as np
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
from zb266_cycle_scaling import fwht
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb278_torus_variance.json'


def torus_edges(n):
    edges = []
    for x in range(n):
        for y in range(n):
            i = x * n + y
            edges.append((i, ((x + 1) % n) * n + y))
            edges.append((i, x * n + (y + 1) % n))
    return edges


def var_p(N, edges, p=30, M=20, grid=64, seed=7):
    C = cost_vec(N, edges).astype(float); dim = 1 << N
    pc = np.array([bin(x).count('1') for x in range(dim)]); eigB = (N - 2 * pc).astype(float)
    def mixer(psi, beta):
        return fwht(np.exp(-1j * beta * eigB) * fwht(psi)) / dim
    rng = np.random.default_rng(seed); vals = []
    for _ in range(M):
        b = rng.uniform(0, 2 * np.pi, p); g = rng.uniform(0, 2 * np.pi, p)
        psi = np.ones(dim, dtype=complex) / np.sqrt(dim)
        for l in range(p - 1):
            psi = psi * np.exp(-1j * g[l] * C); psi = mixer(psi, b[l])
        ts = np.linspace(0, 2 * np.pi, grid, endpoint=False); ev = np.empty(grid)
        for k, t in enumerate(ts):
            phi = psi * np.exp(-1j * t * C); phi = mixer(phi, b[p - 1])
            ev[k] = float(np.sum(C * np.abs(phi) ** 2))
        c = np.fft.fft(ev) / grid; d = np.round(np.fft.fftfreq(grid, d=1 / grid)).astype(int)
        vals.append(float(np.sum(np.abs(c[d != 0]) ** 2)))
    return float(np.mean(vals)), float(np.std(vals) / np.sqrt(M))


def main():
    rows = []; ok = True
    for n in [3, 4]:
        t0 = time.time(); N = n * n; edges = torus_edges(n)
        mean, se = var_p(N, edges)
        row = dict(n=n, N=N, D=4, p=30, M=20, grid=64, mean=mean, se=se,
                   N2=N * N, ratio=mean / (N * N), seconds=time.time() - t0)
        rows.append(row)
        print(f'n={n} N={N} D=4 p=30 V={mean:.6f}±{se:.6f} N^2={N*N} '
              f'ratio={mean/(N*N):.5f} t={time.time()-t0:.1f}s', flush=True)
        if not (mean > 0 and mean < N * N): ok = False
    json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
