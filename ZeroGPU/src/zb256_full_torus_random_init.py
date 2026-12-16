#!/usr/bin/env python3
"""Zb256：N=2,p=1 全参数环面随机初值 + 梯度下降的数值对照。"""
import json, numpy as np
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb256_full_torus_random_init.json'

def main():
    d = 4
    C = np.diag([1., -1., -1., 1.])
    X = np.array([[0., 1.], [1., 0.]])
    B = np.kron(X, np.eye(2)) + np.kron(np.eye(2), X)
    plus = np.ones(d) / 2
    w, V = np.linalg.eigh(B)
    def expB(b):
        return (V * np.exp(-1j * b * w)) @ V.conj().T
    def F(par):
        beta, gamma = par
        psi = np.exp(-1j * gamma * np.diag(C)) * plus
        psi = expB(beta) @ psi
        return float(np.real(np.vdot(psi, C @ psi)))
    def grad(par, eps=1e-6):
        g = np.zeros(2)
        for k in range(2):
            e = np.zeros(2); e[k] = eps
            g[k] = (F(par + e) - F(par - e)) / (2 * eps)
        return g
    rng = np.random.default_rng(0)
    M, T, eta, thresh = 300, 100, 0.05, -0.25
    vals = []
    for _ in range(M):
        par = rng.uniform(0, 2 * np.pi, 2)
        for _t in range(T):
            par = par - eta * grad(par)
        vals.append(F(par))
    vals = np.array(vals)
    succ = int(np.sum(vals <= thresh))
    out = dict(N=2, p=1, M=M, T=T, eta=eta, threshold=thresh, seed=0,
               success=succ, min_val=float(vals.min()), mean_val=float(vals.mean()),
               ok=(succ == M))
    json.dump(out, open(OUT, 'w'), indent=1)
    print(out)
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
