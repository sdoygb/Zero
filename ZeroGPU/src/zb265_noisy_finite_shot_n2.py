#!/usr/bin/env python3
"""Zb265：N=2 边 p=1 的噪声+有限采样端到端成功率精确曲线。"""
import json, sys
import numpy as np
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb265_noisy_finite_shot_n2.json'

def main():
    N = 2; C = cost_vec(N, [(0, 1)]); psi0 = np.ones(1 << N, complex) / SQ(1 << N)
    grid = np.linspace(0, 2 * np.pi, 65)[:-1]
    ideal = np.zeros((len(grid), len(grid)))
    for i, b in enumerate(grid):
        for j, g in enumerate(grid):
            s = state(psi0, [b], [g], N, C)
            ideal[i, j] = float(np.sum(np.abs(s[C == -1]) ** 2))
    rows = []; ok = True
    for q in [1.0, 0.9, 0.7, 0.5, 0.0]:
        noisy = q * ideal + (1 - q) * 0.5
        pmax = float(noisy.max())
        exact = (1 + q) / 2
        good = abs(pmax - exact) < 1e-9
        ok = ok and good
        shots = []
        for M in [1, 2, 5, 10]:
            S = 1 - (1 - pmax) ** M
            shots.append(dict(M=M, S=S))
        rows.append(dict(q=q, noisy_max=pmax, exact=exact, shots=shots))
        print(f'q={q}: noisy_max={pmax:.9f} exact={exact:.9f} shots={shots}', flush=True)
    json.dump({'rows': rows, 'ok': ok, 'ideal_max': float(ideal.max())},
              open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
