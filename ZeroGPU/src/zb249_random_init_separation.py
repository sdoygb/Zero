#!/usr/bin/env python3
"""Zb249：随机初始化分离——小邻域均匀初值下梯度法成功率 0 而 V_p>0。"""
import json, math, sys
import numpy as np
import networkx as nx
from scipy.linalg import expm
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb249_random_init_separation.json'

N = 2; G = nx.path_graph(2); d = 1 << N
C = np.array([float(x) for x in cost_vec(N, [(0, 1)])])
B = np.zeros((d, d))
for i in range(d):
    for j in range(N):
        B[i ^ (1 << j), i] += 1.0
psi0 = np.ones(d, dtype=complex) / math.sqrt(d)


def F(b, g):
    psi = np.exp(-1j * g * C) * psi0
    psi = expm(-1j * b * B) @ psi
    return float(np.real(np.vdot(psi, C * psi)))


def grad(b, g, eps=1e-6):
    return np.array([(F(b + eps, g) - F(b - eps, g)) / (2 * eps),
                     (F(b, g + eps) - F(b, g - eps)) / (2 * eps)])


def main():
    out = {'criteria': [], 'rows': [], 'ok': True}
    def rec(name, cond, detail):
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: out['ok'] = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # grid V1 (same definition as Zb248)
    grid = np.linspace(0, 2 * math.pi, 64, endpoint=False)
    vals = np.array([[F(b, g) for g in grid] for b in grid])
    V1 = float(np.mean(np.var(vals, axis=1)))
    out['V1'] = V1
    rec('V1_positive', V1 > 1e-3, f'V1={V1:.6f}')

    # small-ball random initialization + gradient descent
    delta = 1e-4; eta = 1e-3; T = 50; M = 200
    rng = np.random.default_rng(1)
    max_absF = 0.0; max_grad = 0.0; max_radius_after = 0.0
    costs = []
    for _ in range(M):
        theta = rng.uniform(-delta, delta, size=2)
        for _t in range(T):
            g = grad(theta[0], theta[1])
            theta = theta - eta * g
            max_radius_after = max(max_radius_after, float(np.linalg.norm(theta)))
        val = F(theta[0], theta[1]); costs.append(val)
        max_absF = max(max_absF, abs(val))
        max_grad = max(max_grad, float(np.linalg.norm(grad(theta[0], theta[1]))))
    # success threshold -m/4 = -0.25
    succ = sum(1 for v in costs if v <= -0.25)
    rec('small_ball_success0', succ == 0, f'success={succ}/{M}, max|C|={max_absF:.3e}')
    rec('small_ball_stays_small', max_radius_after < 0.01, f'max_radius={max_radius_after:.3e}')
    out['rows'].append(dict(delta=delta, eta=eta, T=T, M=M,
                            max_abs_cost=max_absF, max_radius=max_radius_after,
                            max_grad=max_grad, success_count=succ, costs=costs[:10]))
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', out['ok'])
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
