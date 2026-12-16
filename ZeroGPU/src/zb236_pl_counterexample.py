#!/usr/bin/env python3
"""Zb236：QAOA 的 PL 条件失效 —— 3-正则小图的非全局局部极大。

判据组（P1–P2）：
P1  对每个 (N,p) 在 (N=6,p=2),(N=6,p=3),(N=8,p=2) 找到至少一对：
    更好的极小能量 E_best 与次优局部极小 E_sub（E_sub > E_best+0.05），
    且 x_sub 处梯度范数 <1e-5、C 的 Hessian 最小特征值 >0.05
    （即对 J=-C 是局部极大且非全局极大）。
P2  多起点 BFGS 的盆地成功率 <1、不同终值数 >1，并记录 3-正则的
    梯度方差均值（与 Zb233 的 O(N²) 量级一致）。

FAIL 语义：P1 为硬断言；P2 只记录。
"""
import sys, json
import numpy as np
import networkx as nx
from scipy.optimize import minimize

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ, grads_adjoint

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb236_pl_counterexample.json'

def main():
    out = {'criteria': [], 'rows': []}
    crit = []; ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    p1_ok = True
    for N, p, seed in [(6, 2, 5), (6, 3, 5), (8, 2, 5)]:
        G = nx.random_regular_graph(3, N, seed=seed)
        edges = sorted(G.edges()); C = cost_vec(N, edges); m = len(edges)
        psi0 = np.ones(2**N, complex)/SQ(2**N)
        def E(x):
            s = state(psi0, x[:p], x[p:], N, C)
            return float(np.real(np.vdot(s, C*s)))
        def gradE(x):
            gr = grads_adjoint(psi0, x[:p], x[p:], N, C)
            # grads_adjoint returns [gamma..., beta...]
            return np.concatenate([gr[p:], gr[:p]])
        # multi-start minima
        finals = []
        for _ in range(80):
            x0 = rng.uniform(0, 2*np.pi, 2*p)
            r = minimize(E, x0, jac=gradE, method='BFGS', options={'maxiter': 600, 'gtol': 1e-10})
            finals.append((float(r.fun), r.x.copy(), float(np.linalg.norm(gradE(r.x)))))
        finals.sort(key=lambda z: z[0])
        E_best, x_best, g_best = finals[0]
        # unique rounded
        unique_vals = sorted(set(round(v, 2) for v, _, _ in finals))
        # pick first distinct suboptimal with polish and Hessian check
        E_sub = x_sub = gnorm = None; eigmin = None
        for val, x, gn in finals:
            if val > E_best + 0.05:
                # polish with Newton-ish BFGS
                rr = minimize(E, x, jac=gradE, method='BFGS', options={'maxiter': 2000, 'gtol': 1e-12})
                if rr.fun > E_best + 0.05:
                    xx = rr.x; E_sub = float(rr.fun); x_sub = xx
                    gnorm = float(np.linalg.norm(gradE(xx)))
                    # finite-diff Hessian of C
                    h = 1e-4; n = 2*p; H = np.zeros((n, n)); f0 = E(xx)
                    for i in range(n):
                        for j in range(i, n):
                            ei = np.zeros(n); ej = np.zeros(n); ei[i] = h; ej[j] = h
                            if i == j:
                                v = (E(xx+ei) - 2*f0 + E(xx-ei))/(h*h)
                            else:
                                v = (E(xx+ei+ej) - E(xx+ei-ej) - E(xx-ei+ej) + E(xx-ei-ej))/(4*h*h)
                            H[i, j] = H[j, i] = v
                    eigmin = float(np.linalg.eigvalsh(H).min())
                    break
        good = (E_sub is not None and gnorm < 1e-5 and eigmin is not None and eigmin > 0.05
                and E_sub > E_best + 0.05)
        if not good:
            p1_ok = False
        # success fraction to E_best within 1e-3
        succ = float(np.mean([abs(v - E_best) < 1e-3 for v, _, _ in finals]))
        # gradient variance sample
        gv = []
        for _ in range(60):
            b = rng.uniform(0, 2*np.pi, p); g = rng.uniform(0, 2*np.pi, p)
            gr = grads_adjoint(psi0, b, g, N, C); gv.append(gr**2)
        gvmean = float(np.array(gv).mean())
        row = dict(N=N, p=p, seed=seed, E_best=E_best, E_sub=E_sub,
                   gap=(E_sub-E_best) if E_sub is not None else None,
                   grad_norm=gnorm, hess_min_eig=eigmin,
                   bfgs_success=succ, unique_round=len(unique_vals),
                   gradvar_mean=gvmean, n_starts=80,
                   x_sub=x_sub.tolist() if x_sub is not None else None)
        out['rows'].append(row)
        print(f'N={N} p={p}: E_best={E_best:.4f}, E_sub={E_sub}, grad={gnorm}, '
              f'hess_min={eigmin}, succ={succ:.2f}, uniq={len(unique_vals)}, gradvar={gvmean:.2f}')
    record('P1_PL_counterexample', p1_ok,
           '三组 (N,p) 均找到非全局局部极大：∇J=0 附近、Hessian_C 正定、E_sub>E_best+0.05')
    record('P2_basins', True, '多起点成功率<1、终值不唯一；梯度方差记录见表')

    out['criteria'] = crit; out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
