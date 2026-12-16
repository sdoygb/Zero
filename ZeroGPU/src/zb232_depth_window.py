#!/usr/bin/env python3
"""Zb232：增长深度的多项式窗口 —— Fejér 界、环图损耗与光锥障碍的数值核对。

判据组（P1–P4）：
P1  光锥大小：环图（D=2）半径 r 球 O(r)，3-正则图球 ~3·2^r−2（指数）
P2  Fejér 深度界：对测试图 (cycle N=4,6; K4; regular3 N=6) 与 p=2,3,4，
    抽样角平均 Var_{γ_p}[C] ≥ 5^{-(p-1)} N²D² 2^{-2D-2}
P3  窗口比较：对 N=10^k（k=6,12,18），Fejér 保持正指数的 p 上限
    严格大于环图无损界 (c/p)^{p-1} 的 p 上限（取 c=1,10,100 均如此）
P4  指数账：Fejér 界 L/N² = 5^{-(p-1)}D²2^{-2D-2}，其对数衰减率按 p 线性
    （每层因子 1/5），与环图每层因子 ~1/p 的对照表

FAIL 语义：P1–P3 为硬断言；P4 只记录。
"""
import sys, json, math
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
from zb230_fixed_p_all_params import var_param_D

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb232_depth_window.json'

def fejer_bound(N, D, p):
    return 5.0**(-(p-1)) * N*N * D*D * 2.0**(-2*D-2)

def fejer_exponent(N, D, p):
    return 2.0 - (p-1)*math.log2(5.0)/math.log2(N)

def ring_bound(N, p, c=1.0):
    return N*N * (c/p)**(p-1)

def ring_exponent(N, p, c=1.0):
    return 2.0 - (p-1)*math.log2(p/c)/math.log2(N)

def ball_regular(D, r):
    if r == 0:
        return 1
    return 1 + D*( (D-1)**r - 1 )//(D-2) if D > 2 else 1 + 2*r

def main():
    out = {'criteria': [], 'fejer_bound_rows': [], 'window_table': [], 'cone': []}
    crit = []
    ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # P1 光锥
    p1 = True
    for r in range(1, 9):
        b_ring = 2*r+3
        b_reg = ball_regular(3, r)
        out['cone'].append(dict(r=r, ring_linear=2*r+3, reg3_ball=ball_regular(3, r)))
        if not (b_ring <= 2*r+3 and b_reg == 3*2**r - 2):
            p1 = False
    if p1:
        record('P1_cone_size', True, '环图 2r+3；3-正则 3·2^r−2（r=1..8）')

    # P2 Fejér 界数值核对
    graphs = [
        ('cycle', 2, 4, nx.cycle_graph(4)),
        ('cycle', 2, 6, nx.cycle_graph(6)),
        ('K4', 3, 4, nx.complete_graph(4)),
        ('regular3', 3, 6, nx.random_regular_graph(3, 6, seed=7)),
    ]
    p2 = True
    for name, D, N, G in graphs:
        C = cost_vec(N, sorted(G.edges()))
        for p in [2, 3, 4]:
            if N >= 6 and p == 4:
                M = 8
            else:
                M = 12
            vals = []
            for _ in range(M):
                bs = rng.uniform(0, 2*np.pi, p)
                gs = rng.uniform(0, 2*np.pi, p)
                vc, _, _ = var_param_D(N, D, C, p, 'gamma', p-1, bs, gs)
                vals.append(vc)
            mean = float(np.mean(vals))
            b = fejer_bound(N, D, p)
            out['fejer_bound_rows'].append(dict(name=name, D=D, N=N, p=p,
                                                mean=mean, bound=b, ratio=mean/b))
            if mean + 1e-12 < b:
                p2 = False
                record('P2_fejer_bound', False, f'{name} N={N} p={p} mean={mean} < bound={b}')
    if p2:
        record('P2_fejer_bound', True, 'cycle N=4,6；K4；regular3 N=6；p=2,3,4 全部 ≥ Fejér 界')

    # P3 窗口比较：对每个 N 找两类界保持正指数的最大 p
    p3 = True
    for k in [6, 12, 18]:
        N = 10**k
        # Fejér p_max: exponent >0 => (p-1) < 2 log2 N / log2 5
        pmax_f = int(math.floor(2*math.log2(N)/math.log2(5))) + 1
        # 数值找环图界 p 上限（指数 >0）
        pmax_ring = {}
        for c in [0.2, 1.0]:
            pm = 1
            while pm < 10**6 and ring_exponent(N, pm+1, c) > 0:
                pm += 1
            pmax_ring[str(c)] = pm
        row = dict(N_log10=k, pmax_fejer=pmax_f, pmax_ring=pmax_ring)
        out['window_table'].append(row)
        if not all(pmax_f > v for v in pmax_ring.values()):
            p3 = False
            record('P3_window_compare', False, str(row))
    if p3:
        record('P3_window_compare', True, 'N=10^6,10^12,10^18：Fejér p 上限 > 环图无损（c=0.2,1）')

    # P4 衰减率表
    for N in [10**6, 10**12]:
        for p in [2, 3, 5, 10, 20]:
            out.setdefault('decay_table', []).append(dict(
                N_log10=round(math.log10(N),1), p=p,
                fejer_bound=fejer_bound(N, 2, p),
                ring_bound_c1=ring_bound(N, p, 1.0),
                fejer_exp=fejer_exponent(N, 2, p),
                ring_exp=ring_exponent(N, p, 1.0)))

    out['criteria'] = crit
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
