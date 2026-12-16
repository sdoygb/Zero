#!/usr/bin/env python3
"""Zb266：环 N=14,16,18 的深 p 方差（全空间 + 快速 Walsh-Hadamard 混合）。
B=ΣX 在 Walsh 基对角（本征值 N-2|S|）；C 在计算基对角。
每个样本只在 p-1 层后枚举最终 γ_p（网格 4N），FFT 取方差。
"""
import json, sys, time
import numpy as np
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb266_cycle_scaling.json'


def fwht(a):
    n = a.shape[0]; h = 1
    a = a.copy()
    while h < n:
        a = a.reshape(-1, 2 * h)
        x = a[:, :h].copy(); y = a[:, h:].copy()
        a[:, :h] = x + y; a[:, h:] = x - y
        a = a.reshape(n)
        h *= 2
    return a


def main():
    rows = []; ok = True
    # verify FWT mixer against direct state() on N=8
    Nv = 8; dimv = 1 << Nv; Cv = cost_vec(Nv, [(i, (i + 1) % Nv) for i in range(Nv)]).astype(float)
    pcv = np.array([bin(x).count('1') for x in range(dimv)]); eigv = (Nv - 2 * pcv).astype(float)
    rngv = np.random.default_rng(7); pv = 4
    bv = rngv.uniform(0, 2 * np.pi, pv); gv = rngv.uniform(0, 2 * np.pi, pv)
    psi_v = np.ones(dimv, dtype=complex) / np.sqrt(dimv)
    for l in range(pv):
        psi_v = psi_v * np.exp(-1j * gv[l] * Cv)
        psi_v = fwht(np.exp(-1j * bv[l] * eigv) * fwht(psi_v)) / dimv
    psi_ref = state(np.ones(dimv, dtype=complex) / np.sqrt(dimv), bv, gv, Nv, Cv)
    vdiff = float(np.linalg.norm(psi_v - psi_ref))
    print(f'FWT check N=8 state diff={vdiff:.2e}', flush=True)
    if vdiff > 1e-11: ok = False
    for N in [10, 12, 14, 16]:
        t0 = time.time(); dim = 1 << N
        edges = [(i, (i + 1) % N) for i in range(N)]
        C = cost_vec(N, edges).astype(float)
        s = np.arange(dim); pc = np.array([bin(int(x)).count('1') for x in range(dim)])
        eigB = (N - 2 * pc).astype(float)
        rng = np.random.default_rng(1000 + N)
        p = 30; M = 30; grid = 4 * N
        def mixer(psi, beta):
            return fwht(np.exp(-1j * beta * eigB) * fwht(psi)) / dim
        vals = []
        for _ in range(M):
            b = rng.uniform(0, 2 * np.pi, p); g = rng.uniform(0, 2 * np.pi, p)
            psi = np.ones(dim, dtype=complex) / np.sqrt(dim)
            for l in range(p - 1):
                psi = psi * np.exp(-1j * g[l] * C)
                psi = mixer(psi, b[l])
            ts = np.linspace(0, 2 * np.pi, grid, endpoint=False)
            ev = np.empty(grid)
            for k, t in enumerate(ts):
                phi = psi * np.exp(-1j * t * C)
                phi = mixer(phi, b[p - 1])
                ev[k] = float(np.sum(C * (np.abs(phi) ** 2)))
            c = np.fft.fft(ev) / grid
            d = np.round(np.fft.fftfreq(grid, d=1 / grid)).astype(int)
            vals.append(float(np.sum(np.abs(c[d != 0]) ** 2)))
        mean = float(np.mean(vals)); se = float(np.std(vals) / np.sqrt(M))
        rows.append(dict(N=N, p=p, M=M, grid=grid, mean=mean, se=se,
                         N2_24=N * N / 24.0, ratio=mean / (N * N / 24.0)))
        print(f'N={N} p={p} V={mean:.4f}±{se:.4f} N^2/24={N*N/24:.4f} '
              f'ratio={mean/(N*N/24):.3f} t={time.time()-t0:.1f}s', flush=True)
        if not (mean > 0 and abs(mean / (N * N / 24.0) - 1) < 0.6):
            ok = False
    print('PASS' if ok else 'FAIL', 'all')
    json.dump({'fwt_check_N8': vdiff, 'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
