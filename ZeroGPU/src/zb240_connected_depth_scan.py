#!/usr/bin/env python3
"""Zb240：连通图深度窗口（p≫log N）的数值扫描与路线障碍。

只做数值扫描：对连通图（环 N=6,8,10；3-正则 N=6,8）在 p=10,20,30
估计 E Var_{γ_p}[C] 并给标准误。**不据此下渐近结论**。

判据组（P1）：所有样本均值 >0（正值）；记录数据供正式篇引用。
FAIL 语义：P1 为硬断言（数值正值）；其余只记录。
"""
import sys, json, time
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb240_connected_depth_scan.json'

def var_last(N, C, p, b, g, grid=24):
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
    rows = []
    ok = True
    families = [('cycle6', nx.cycle_graph(6), 100),
                ('cycle8', nx.cycle_graph(8), 60),
                ('cycle10', nx.cycle_graph(10), 30),
                ('reg3_6', nx.random_regular_graph(3, 6, seed=5), 100),
                ('reg3_8', nx.random_regular_graph(3, 8, seed=5), 30)]
    for name, G, M in families:
        N = G.number_of_nodes(); C = cost_vec(N, sorted(G.edges()))
        for p in [10, 20, 30]:
            t0 = time.time()
            vals = [var_last(N, C, p, rng.uniform(0, 2*np.pi, p),
                             rng.uniform(0, 2*np.pi, p)) for _ in range(M)]
            mean = float(np.mean(vals)); se = float(np.std(vals)/np.sqrt(M))
            if mean <= 0:
                ok = False
            rows.append(dict(name=name, N=N, D=G.number_of_edges()*2//N, p=p,
                             M=M, mean=mean, se=se, N2_over_24=N*N/24.0,
                             seconds=round(time.time()-t0, 2)))
            print(f'{name} N={N} p={p}: mean={mean:.3f}±{se:.3f} '
                  f'N2/24={N*N/24.0:.2f} t={time.time()-t0:.1f}s')
    out = {'rows': rows, 'ok': ok,
           'note': '数值扫描，不据此下渐近结论；p≫log N 的连通图问题仍开放'}
    json.dump(out, open(OUT, 'w'), indent=1)
    print('PASS P1_positive' if ok else 'FAIL P1_positive')
    print('saved', OUT)

if __name__ == '__main__':
    main()
