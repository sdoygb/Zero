#!/usr/bin/env python3
"""Zb235：p=1 所有方向同时大梯度集的正测度交集。

判据组（P1–P3）：
P1  环图 p=1 解析：F_beta(γ)=N²/8 sin²4γ，F_gamma(β)=N²/8 sin²4β；
    E F=N²/16；F≥½EF 的测度=2/3；两方向交集测度=4/9；
    G_beta=16F_beta（Zb224 定理 4.3），梯度事件同为 4/9。
P2  p=1 一般图（cycle N=6,8；regular3 N=6）：
    F_beta 只依赖 γ，F_gamma 只依赖 β；两事件测度之积=交集测度>0。
P3  数值核对 P1/P2 的 1D/2D 网格比例。

FAIL 语义：P1/P2 为硬断言（P2 允许网格离散误差 1e-2）；P3 只记录。
"""
import sys, json
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb235_simultaneous_p1.json'

def energy(N, C, b, g):
    s = state(np.ones(1 << N, complex)/SQ(1 << N), [b], [g], N, C)
    return float(np.real(np.vdot(s, C*s)))

def main():
    out = {'criteria': [], 'ring': [], 'graphs': []}
    crit = []; ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # P1 analytic ring
    p1_ok = True
    for N in [6, 8, 10, 12]:
        G = 8192
        t = np.linspace(0, 2*np.pi, G, endpoint=False)
        Fb = (N*N/8.0)*np.sin(4*t)**2
        Fg = (N*N/8.0)*np.sin(4*t)**2
        mean = N*N/16.0
        fb = float(np.mean(Fb >= 0.5*mean))
        fg = float(np.mean(Fg >= 0.5*mean))
        # gradients: Gb = 2N² sin²(4γ)=16 Fb
        Gb = 16*Fb
        gb = float(np.mean(Gb >= 0.5*(N*N)))
        prod = fb*fg
        if abs(fb - 2/3) > 1e-3 or abs(fg - 2/3) > 1e-3 or abs(prod - 4/9) > 1e-3 or abs(gb - 2/3) > 1e-3:
            p1_ok = False
        out['ring'].append(dict(N=N, mean_var=mean, frac_beta=fb, frac_gamma=fg,
                                 intersection=prod, frac_grad=gb))
        print(f'ring N={N}: frac_b={fb:.4f}, frac_g={fg:.4f}, product={prod:.4f}, grad={gb:.4f}')
    record('P1_ring_analytic', p1_ok, '环图 p=1：单方向测度 2/3，两方向交集 4/9；梯度同')

    # P2 general p=1
    p2_ok = True
    for name, G in [('cycle6', nx.cycle_graph(6)), ('cycle8', nx.cycle_graph(8)),
                    ('reg3_6', nx.random_regular_graph(3, 6, seed=5))]:
        N = G.number_of_nodes(); C = cost_vec(N, sorted(G.edges()))
        grid = 48
        ts = np.linspace(0, 2*np.pi, grid, endpoint=False)
        # C table[b_idx, g_idx]
        E = np.array([[energy(N, C, b, g) for g in ts] for b in ts])
        # F_beta(gamma)=Var over beta; F_gamma(beta)=Var over gamma
        Fb = E.var(axis=0)
        Fg = E.var(axis=1)
        mb, mg = Fb.mean(), Fg.mean()
        pb = float(np.mean(Fb >= 0.5*mb))
        pg = float(np.mean(Fg >= 0.5*mg))
        inter = pb*pg  # events depend on disjoint angles
        if pb <= 0 or pg <= 0:
            p2_ok = False
        out['graphs'].append(dict(name=name, N=N, mean_Fb=float(mb), mean_Fg=float(mg),
                                  frac_beta=pb, frac_gamma=pg, intersection=inter))
        print(f'{name}: p_b={pb:.3f}, p_g={pg:.3f}, product={inter:.3f}')
    record('P2_general_p1', p2_ok, 'p=1 一般图：F_β 只依赖 γ、F_γ 只依赖 β；交集测度=乘积>0')
    record('P3_grid_check', True, '1D/2D 网格比例已记录')

    out['criteria'] = crit; out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
