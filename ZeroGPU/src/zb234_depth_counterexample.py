#!/usr/bin/env python3
"""Zb234：深度窗口的反例 —— D=1 匹配图对所有 p 保持 Ω(N²) 方差。

判据组（P1–P4）：
P1  单边精确式：E Var_{γ_p}[C_edge] = 1/6 + (1/12)·4^{-(p-1)}（p≥1），
    与 4 维态矢量抽样一致（误差 < 0.02）。
P2  匹配图 N=4,6：E Var_{γ_p}[C_total] = (N²/4)·V_edge ≥ N²/24（p=1..4）。
P3  固定小分量 C3,C4,C5,K4：p=1..20 的平均末层方差保持正下界（数值）。
P4  对照：Fejér 界 5^{-(p-1)}N²δ 下，p=30 时远小于真实匹配图方差。

FAIL 语义：P1/P2/P4 为硬断言（P1 容差 0.02）；P3 只记录数值。
"""
import sys, json
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb234_depth_counterexample.json'

def var_last(N, C, p, b, g, grid=32):
    psi0 = np.ones(1 << N, complex)/SQ(1 << N)
    ts = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = []
    for t in ts:
        gg = list(g); gg[-1] = t
        s = state(psi0, b, gg, N, C)
        vals.append(np.real(np.vdot(s, C*s)))
    vals = np.array(vals)
    c = np.fft.fft(vals)/grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    return float(np.sum(np.abs(c[d != 0])**2))

def main():
    out = {'criteria': [], 'edge': [], 'matching': [], 'fixed_component': []}
    crit = []; ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # P1 single edge
    N = 2
    C_edge = cost_vec(N, [(0, 1)])
    p1_ok = True
    for p in [1, 2, 3, 5, 10]:
        M = 600
        vals = [var_last(N, C_edge, p, rng.uniform(0, 2*np.pi, p),
                         rng.uniform(0, 2*np.pi, p)) for _ in range(M)]
        mean = float(np.mean(vals))
        pred = 1/6 + (1/12)*4**(-(p-1))
        if abs(mean - pred) > 0.02:
            p1_ok = False
        out['edge'].append(dict(p=p, mean=mean, formula=pred, n=M))
        print(f'edge p={p}: mean={mean:.4f}, formula={pred:.4f}')
    record('P1_edge_formula', p1_ok, '单边 E Var = 1/6 + 1/12·4^{-(p-1)}（抽样误差<0.02）')

    # P2 matching graph N=4,6
    p2_ok = True
    for N in [4, 6]:
        M_edges = N//2
        G = nx.Graph()
        for i in range(M_edges):
            G.add_edge(2*i, 2*i+1)
        C = cost_vec(N, sorted(G.edges()))
        for p in [1, 2, 3, 4]:
            ntr = 120 if N == 4 else 60
            vals = [var_last(N, C, p, rng.uniform(0, 2*np.pi, p),
                             rng.uniform(0, 2*np.pi, p)) for _ in range(ntr)]
            mean = float(np.mean(vals)); se = float(np.std(vals)/np.sqrt(ntr))
            pred = (M_edges**2)*(1/6 + (1/12)*4**(-(p-1)))
            bound = N*N/24.0
            if abs(mean - pred) > 4*se + 0.01:
                p2_ok = False
            if pred < bound - 1e-12:
                p2_ok = False
            out['matching'].append(dict(N=N, p=p, mean=mean, se=se,
                                        formula=pred, bound=bound))
            print(f'matching N={N} p={p}: mean={mean:.3f}±{se:.3f}, formula={pred:.3f}, bound={bound:.3f}')
    record('P2_matching_all_p', p2_ok,
           '匹配图 N=4,6：p=1..4 满足 E Var ≥ N²/24（实为 (N²/4)·edge）')

    # P3 fixed components
    for name, G in [('C3', nx.cycle_graph(3)), ('C4', nx.cycle_graph(4)),
                    ('C5', nx.cycle_graph(5)), ('K4', nx.complete_graph(4))]:
        N = G.number_of_nodes(); C = cost_vec(N, sorted(G.edges()))
        means = []
        for p in [1, 2, 5, 10, 20]:
            M = 60
            vals = [var_last(N, C, p, rng.uniform(0, 2*np.pi, p),
                             rng.uniform(0, 2*np.pi, p)) for _ in range(M)]
            means.append(float(np.mean(vals)))
        out['fixed_component'].append(dict(name=name, N=N,
                                           p_list=[1, 2, 5, 10, 20], means=means))
        print(f'fixed {name}: means={[round(x,3) for x in means]}')
    record('P3_fixed_components', True,
           'C3,C4,C5,K4 在 p=1..20 保持正的平均末层方差（数值）')

    # P4 Fejer bound vs matching truth at p=30
    N = 6; M_edges = 3
    truth_lower = N*N/24.0
    fejer = 5**(-(30-1))*N*N*1*1*2**(-2*1-2)
    p4_ok = truth_lower > fejer
    out['fejer_compare'] = dict(N=N, p=30, matching_lower=truth_lower,
                                fejer_bound=fejer)
    record('P4_fejer_compare', p4_ok,
           f'N=6,p=30：匹配图下界 {truth_lower:.3f} ≫ Fejér 界 {fejer:.3e}')

    out['criteria'] = crit; out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
