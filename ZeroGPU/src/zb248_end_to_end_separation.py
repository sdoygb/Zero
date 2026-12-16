#!/usr/bin/env python3
"""Zb248：端到端成功率的定义与三个精确分离（噪声、有限采样、驻点陷阱）。"""
import json, math, sys
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb248_end_to_end_separation.json'

def pauli_x_all(N):
    X = np.array([[0, 1], [1, 0]], dtype=complex); P = np.array([[1.0]], dtype=complex)
    for _ in range(N): P = np.kron(P, X)
    return P

def ops(N, G):
    d = 1 << N
    C = np.array([float(x) for x in cost_vec(N, sorted(G.edges()))])
    # B in computational basis
    B = np.zeros((d, d), dtype=float)
    for i in range(d):
        for j in range(N): B[i ^ (1 << j), i] += 1.0
    return C, B

def state_qaoa(N, G, beta, gamma):
    C, B = ops(N, G); d = 1 << N
    psi = np.ones(d, dtype=complex) / math.sqrt(d)
    for b, g in zip(beta, gamma):
        psi = np.exp(-1j * g * C) * psi
        from scipy.linalg import expm
        psi = expm(-1j * b * B) @ psi
    return psi, C

def apply_noise(rho, q):
    d = rho.shape[0]
    return q * rho + (1 - q) * np.eye(d, dtype=complex) / d

def noisy_rho(N, G, beta, gamma, q):
    C, B = ops(N, G); d = 1 << N
    psi = np.ones(d, dtype=complex) / math.sqrt(d)
    rho = np.outer(psi, psi.conj())
    for b, g in zip(beta, gamma):
        Uc = np.diag(np.exp(-1j * g * C))
        Ub = np.diag(np.exp(-1j * b * np.diag(B))) if False else None
        # use matrix exponential for B via diag of X? directly expm
        from scipy.linalg import expm
        rho = expm(-1j * g * np.diag(C)) @ rho @ expm(1j * g * np.diag(C))
        rho = expm(-1j * b * B) @ rho @ expm(1j * b * B)
        rho = apply_noise(rho, q)
    return rho

def main():
    N = 4; G = nx.cycle_graph(4)
    out = {'criteria': [], 'rows': [], 'ok': True}

    def rec(name, cond, detail):
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: out['ok'] = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # 1) noise decomposition: rho_noisy = q^p rho_ideal + (1-q^p) I/d
    from scipy.linalg import expm
    d = 1 << N; C, B = ops(N, G)
    beta = [0.37, 0.52]; gamma = [0.61, 0.43]; q = 0.72; p = 2
    psi = np.ones(d, dtype=complex) / math.sqrt(d)
    rho = np.outer(psi, psi.conj())
    for b, g in zip(beta, gamma):
        rho = expm(-1j * g * np.diag(C)) @ rho @ expm(1j * g * np.diag(C))
        rho = expm(-1j * b * B) @ rho @ expm(1j * b * B)
    ideal = rho.copy()
    # noisy layer-by-layer
    from scipy.linalg import expm as _e
    rho_n = np.outer(psi, psi.conj())
    for b, g in zip(beta, gamma):
        rho_n = _e(-1j * g * np.diag(C)) @ rho_n @ _e(1j * g * np.diag(C))
        rho_n = _e(-1j * b * B) @ rho_n @ _e(1j * b * B)
        rho_n = apply_noise(rho_n, q)
    pred = (q ** p) * ideal + (1 - q ** p) * np.eye(d, dtype=complex) / d
    err = float(np.max(np.abs(rho_n - pred)))
    out['rows'].append(dict(kind='noise_decomp', p=p, q=q, max_abs_err=err))
    rec('noise_decomp', err < 1e-10, f'max err={err:.2e}')
    rec('noise_q0_uniform', float(np.max(np.abs(apply_noise(ideal, 0.0) - np.eye(d)/d))) < 1e-12,
        'q=0 gives maximally mixed I/d independent of parameters')

    # 2) finite-shot final measurement success probability
    P = 0.5
    rows = []
    for M in [1, 5, 10, 20]:
        S = 1 - (1 - P) ** M
        rows.append(dict(kind='finite_shot', P=P, M=M, S=S))
    out['rows'].extend(rows)
    rec('finite_shot_M1', abs(rows[0]['S'] - 0.5) < 1e-12, 'P=0.5,M=1 => S=0.5')
    rec('finite_shot_M10', abs(rows[2]['S'] - (1 - 0.5**10)) < 1e-12, 'P=0.5,M=10 => S=1-2^-10')
    rec('finite_shot_strict', all(r['S'] < 1 - 1e-15 for r in rows), 'S<1 for finite M, P<1')

    # 3) stationary origin: all beta=0 and all gamma=0
    beta0 = [0.0, 0.0]; gamma0 = [0.0, 0.0]
    psi0, _ = state_qaoa(N, G, beta0, gamma0)
    Cexp = float(np.real(np.vdot(psi0, C * psi0)))
    # finite-difference gradient wrt beta and gamma at beta=0, gamma=gamma0
    eps = 1e-6; grads = []
    for k in range(2):
        for which in ['beta', 'gamma']:
            bp = beta0.copy(); gp = gamma0.copy()
            if which == 'beta': bp[k] += eps
            else: gp[k] += eps
            pp, _ = state_qaoa(N, G, bp, gp)
            pm, _ = state_qaoa(N, G, [beta0[j] - (eps if (which=='beta' and j==k) else 0) for j in range(2)],
                               [gamma0[j] - (eps if (which=='gamma' and j==k) else 0) for j in range(2)])
            Ep = float(np.real(np.vdot(pp, C * pp)))
            Em = float(np.real(np.vdot(pm, C * pm)))
            grads.append((Ep - Em)/(2*eps))
    gmax = max(abs(x) for x in grads)
    out['rows'].append(dict(kind='stationary', Cexp=Cexp, grads=grads, gmax=gmax))
    rec('stationary_cost0', abs(Cexp) < 1e-10, f'Cexp={Cexp:.2e}')
    rec('stationary_grad0', gmax < 1e-7, f'max |grad|={gmax:.2e}')

    # 4) V_1 positive on the N=2 edge (grid estimate; C4 has zero p=1 variance)
    G2 = nx.path_graph(2)
    grid = np.linspace(0, 2*math.pi, 64, endpoint=False)
    vals = np.zeros((len(grid), len(grid)))
    for i, b in enumerate(grid):
        for j, g in enumerate(grid):
            psi, _ = state_qaoa(2, G2, [b], [g])
            C2 = np.array([float(x) for x in cost_vec(2, [(0, 1)])])
            vals[i, j] = float(np.real(np.vdot(psi, C2 * psi)))
    V1 = float(np.mean(np.var(vals, axis=1)))
    out['rows'].append(dict(kind='V1_grid_N2', V1=V1, grid=64))
    rec('V1_positive_N2', V1 > 1e-3, f'V1≈{V1:.6f}')

    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', out['ok'])
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
