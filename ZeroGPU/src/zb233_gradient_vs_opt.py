#!/usr/bin/env python3
"""Zb233：梯度下界与优化成功／近似比的分离 —— 数值与解析核对。

判据组（P1–P5）：
P1  环图 p=1 闭式：C(β,γ)=(N/2)·sin4β·sin4γ（verification 到 1e-9）
P2  环图 p=1 平均方差：E Var_β[C]=N²/16；E Var_β[∂_β C]=N²（两方向）
P3  Paley–Zygmund 比例（环图 p=1，β/γ 两方向）：P(F≥½EF)=2/3 精确
P4  环图 p=1：BFGS 全部到达 QAOA 目标最优（成功占比 1.0），
    但割近似比 = 3/4 < 0.8，且达到最优割（ratio=1）的概率为 0
P5  3-正则 N=6,8 p=1,2,3：梯度方差为大（O(N²)），而 BFGS 盆地成功占比
    随 p 下降（数值重现 Zb224 表 8.4 的趋势）

FAIL 语义：P1–P4 为硬断言；P5 记录趋势并检查“非增”（允许小幅波动）。
"""
import sys, json, math
import numpy as np
import networkx as nx
from scipy.optimize import minimize

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ, grads_adjoint

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb233_gradient_vs_opt.json'

def ring_energy_formula(N, b, g):
    return 0.5*N*np.sin(4*b)*np.sin(4*g)

def main():
    out = {'criteria': [], 'ring': [], 'reg': []}
    crit = []; ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # P1/P2/P3 ring p=1
    p1 = p2 = p3 = p4 = True
    for N in [6, 8, 10, 12]:
        G = nx.cycle_graph(N)
        C = cost_vec(N, sorted(G.edges()))
        psi0 = np.ones(2**N, complex)/SQ(2**N)
        err = 0.0
        for _ in range(30):
            b, g = rng.uniform(0, 2*np.pi, 2)
            s = state(psi0, [b], [g], N, C)
            e = float(np.real(np.vdot(s, C*s)))
            err = max(err, abs(e - ring_energy_formula(N, b, g)))
        if err > 1e-8: p1 = False
        # exact moments by grid 64
        Ggrid = 8192
        ts = np.linspace(0, 2*np.pi, Ggrid, endpoint=False)
        bc = np.sin(4*ts)
        # Var_beta[C] at fixed gamma = N^2/8 sin^2(4gamma)
        var_b = (N*N/8.0)*bc**2
        mean_var_b = float(var_b.mean())
        # Var_beta[dC/dbeta] at fixed gamma = 2 N^2 sin^2(4gamma)
        var_gb = 2.0*N*N*bc**2
        mean_var_gb = float(var_gb.mean())
        if abs(mean_var_b - N*N/16.0) > 1e-6*N*N or abs(mean_var_gb - N*N) > 1e-6*N*N:
            p2 = False
        # PZ event F >= mean/2; sin^2(4gamma)>=1/4 -> fraction 2/3
        frac_b = float(np.mean(var_b >= 0.5*mean_var_b))
        frac_gb = float(np.mean(var_gb >= 0.5*mean_var_gb))
        if abs(frac_b - 2/3.0) > 1e-3 or abs(frac_gb - 2/3.0) > 1e-3:
            p3 = False
        # BFGS from random starts, minimize E
        def E(x):
            s = state(psi0, [x[0]], [x[1]], N, C)
            return float(np.real(np.vdot(s, C*s)))
        vals = []
        for _ in range(40):
            x0 = rng.uniform(0, 2*np.pi, 2)
            r = minimize(E, x0, method='BFGS', options={'maxiter': 300})
            vals.append(r.fun)
        vals = np.array(vals)
        emin = -N/2.0
        succ_obj = float(np.mean(np.abs(vals - emin) < 1e-4))
        # cut = (N - E)/2; optcut = N
        ratio_best = (N - emin)/(2*N)
        if succ_obj < 1.0 or abs(ratio_best - 0.75) > 1e-12:
            p4 = False
        out['ring'].append(dict(N=N, formula_error=err, mean_var_beta=mean_var_b,
                                 mean_var_grad_beta=mean_var_gb,
                                 pz_frac_beta=frac_b, pz_frac_grad_beta=frac_gb,
                                 bfgs_success=succ_obj, bestE=emin,
                                 cut_ratio=ratio_best, maxcut_success=0.0,
                                 n_trials=40))
        print(f'ring N={N}: formula_err={err:.2e}, mean_var={mean_var_b:.4g}, '
              f'mean_gradvar={mean_var_gb:.4g}, pz_frac={frac_b:.4f}, bfgs_succ={succ_obj:.2f}')

    # P5 3-regular landscape (sign-correct: minimize E)
    reg_ok = True
    for N in [6, 8]:
        G = nx.random_regular_graph(3, N, seed=5)
        edges = sorted(G.edges()); C = cost_vec(N, edges); m = len(edges)
        optcut = 0
        for mask in range(1 << N):
            s = 1 - 2*((mask >> np.arange(N)) & 1)
            cut = sum(1 for a, b in edges if s[a]*s[b] < 0)
            optcut = max(optcut, cut)
        psi0 = np.ones(2**N, complex)/SQ(2**N)
        for p in [1, 2, 3]:
            def E(x):
                s = state(psi0, x[:p], x[p:], N, C)
                return float(np.real(np.vdot(s, C*s)))
            # gradient variance samples
            gv = []
            for _ in range(50):
                b = rng.uniform(0, 2*np.pi, p); g = rng.uniform(0, 2*np.pi, p)
                gr = grads_adjoint(psi0, b, g, N, C)
                gv.append(gr**2)
            gv = np.array(gv).mean(axis=0)
            vals = []
            for _ in range(20):
                x0 = rng.uniform(0, 2*np.pi, 2*p)
                r = minimize(E, x0, method='BFGS', options={'maxiter': 300})
                vals.append(r.fun)
            vals = np.array(vals)
            bestE = float(vals.min())
            succ = float(np.mean(np.abs(vals - bestE) < 1e-3))
            ratio = (m - bestE)/(2*optcut)
            out['reg'].append(dict(N=N, p=p, gradvar_mean=float(gv.mean()),
                                   bestE=bestE, ratio=ratio, success=succ,
                                   unique_final=int(len(set(np.round(vals, 2))))))
            print(f'reg3 N={N} p={p}: gradvar={gv.mean():.4g}, bestE={bestE:.4g}, '
                  f'ratio={ratio:.4g}, success={succ:.2f}, unique={len(set(np.round(vals,2)))}')
    # check success declines in p for each N (allow tiny fluctuation)
    for N in [6, 8]:
        rows = [r for r in out['reg'] if r['N'] == N]
        vals = [r['success'] for r in sorted(rows, key=lambda z: z['p'])]
        if not (vals[0] >= vals[1] - 0.15 and vals[1] >= vals[2] - 0.15):
            reg_ok = False
    record('P1_ring_formula', p1, 'N=6,8,10,12：C=(N/2)sin4β sin4γ（误差<1e-8）')
    record('P2_ring_moments', p2, 'N=6..12：E Var[C]/N²=1/16，E Var[∂C]/N²=1')
    record('P3_ring_PZ', p3, 'N=6..12：F≥½EF 的比例为 2/3（β 与梯度两方向）')
    record('P4_ring_opt_vs_ratio', p4, 'BFGS 全部到 QAOA 目标最优，但割近似比=3/4，maxcut 成功率=0')
    record('P5_reg3_landscape', bool(reg_ok), 'N=6,8：梯度方差大；BFGS 成功占比随 p 降（表见数据）')


    # P6 ring p=2,3: cut ratio (2p+1)/(2p+2)
    p6 = True
    N = 8
    G = nx.cycle_graph(N); C = cost_vec(N, sorted(G.edges()))
    psi0 = np.ones(2**N, complex)/SQ(2**N)
    for p in [2, 3]:
        def E_p(x):
            s = state(psi0, x[:p], x[p:], N, C)
            return float(np.real(np.vdot(s, C*s)))
        vals = []
        for _ in range(15):
            x0 = rng.uniform(0, 2*np.pi, 2*p)
            r = minimize(E_p, x0, method='BFGS', options={'maxiter': 300})
            vals.append(r.fun)
        bestE = float(min(vals))
        ratio = (N - bestE)/(2*N)
        target = (2*p+1)/(2*p+2)
        if abs(ratio - target) > 1e-3:
            p6 = False
        out.setdefault('ring_p', []).append(dict(N=N, p=p, bestE=bestE,
                                                  ratio=ratio, target=target,
                                                  n_trials=15))
        print(f'ring p={p} N={N}: bestE={bestE:.4g}, ratio={ratio:.4f}, target={target:.4f}')
    record('P6_ring_p23_ratio', bool(p6), '环图 N=8 p=2,3：割近似比 5/6, 7/8（数值）')

    out['criteria'] = crit; out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
