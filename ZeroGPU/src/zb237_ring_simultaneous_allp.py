#!/usr/bin/env python3
"""Zb237：环图任意固定 p 的所有方向同时大梯度集。

判据组（P1–P2）：
P1  环图平移不变性：F_j/N² 在 N 大到光锥不绕环后与 N 无关
    （p=2: N=8,10；p=3: N=10,12）。
P2  固定样本角点上所有 2p 个方向的 Var_{θ_j}[C]/N² 均 >0；
    且多个随机角点同样全正（数值印证解析性/全测度论证）。

FAIL 语义：P1 为硬断言（N 无关误差 <2e-3）；P2 为硬断言（全正）。
"""
import sys, json
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb237_ring_simultaneous_allp.json'

def directional_vars(N, p, theta, grid=32):
    G = nx.cycle_graph(N); C = cost_vec(N, sorted(G.edges()))
    psi0 = np.ones(1 << N, complex)/SQ(1 << N)
    ts = np.linspace(0, 2*np.pi, grid, endpoint=False)
    out = []
    for j in range(2*p):
        vals = []
        for t in ts:
            th = list(theta); th[j] = t
            s = state(psi0, th[:p], th[p:], N, C)
            vals.append(np.real(np.vdot(s, C*s)))
        out.append(float(np.var(vals)))
    return out

def main():
    out = {'criteria': [], 'rows': [], 'multi_points': []}
    crit = []; ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    p1_ok = True
    for p, Ns in [(2, [8, 10]), (3, [10, 12])]:
        theta = rng.uniform(0, 2*np.pi, 2*p)
        rows = []
        for N in Ns:
            F = directional_vars(N, p, theta)
            vals = [x/(N*N) for x in F]
            rows.append((N, vals))
            print(f'p={p} N={N}: F/N^2 = {[round(x,5) for x in vals]}')
        diff = max(abs(a-b) for a, b in zip(rows[0][1], rows[1][1]))
        if diff > 2e-3:
            p1_ok = False
        out['rows'].append(dict(p=p, Ns=Ns, values=[r[1] for r in rows], max_diff=diff))
    record('P1_ring_N_independence', p1_ok,
           '环图 p=2,3 的 F_j/N² 在 N 足够大后与 N 无关（差 <2e-3）')

    p2_ok = True
    for p, N in [(2, 10), (3, 12)]:
        for trial in range(5):
            theta = rng.uniform(0, 2*np.pi, 2*p)
            F = directional_vars(N, p, theta)
            vals = [x/(N*N) for x in F]
            if min(vals) <= 0:
                p2_ok = False
            out['multi_points'].append(dict(p=p, N=N, trial=trial,
                                            vals=vals, min_val=min(vals)))
            print(f'p={p} N={N} trial={trial}: min F/N^2 = {min(vals):.5f}')
    record('P2_all_directions_positive', p2_ok,
           '样本角点上所有 2p 个方向 Var_{θ_j}[C]/N² 均 >0（随机 5 点）')

    out['criteria'] = crit; out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
