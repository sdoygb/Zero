#!/usr/bin/env python3
"""Zb231：典型参数概率下界 —— 有界方差 + Paley–Zygmund 的数值核验。

判据组（P1–P5）：
P1  点态上界：F_j = Var_{theta_j}[C] ≤ N²D²/4（所有采样点）
P2  二阶矩界：E[F_j²] ≤ (N²D²/4) E[F_j]（按样本估计）
P3  梯度：G_j = Var_{theta_j}[∂_theta C] ≥ F_j（整数频率，所有采样点）
P4  Paley–Zygmund 事件：F_j ≥ mean(F_j)/2 的样本比例
    ≥ mean(F_j)/(N²D²)（样本估计，数值核对定理 3.1）
P5  记录各 (p, graph, N, direction) 的 mean/N²、二阶矩比、PZ 比例

FAIL 语义：P1–P4 为硬断言；P5 只作表。
"""
import sys, json
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
from zb230_fixed_p_all_params import var_param_D

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb231_typical_params.json'

def main():
    out = {'criteria': [], 'rows': []}
    crit = []
    ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    graphs = [
        ('cycle', 2, 6, nx.cycle_graph(6)),
        ('cycle', 2, 8, nx.cycle_graph(8)),
        ('regular3', 3, 6, nx.random_regular_graph(3, 6, seed=7)),
        ('regular3', 3, 8, nx.random_regular_graph(3, 8, seed=7)),
    ]

    p1_ok = p2_ok = p3_ok = p4_ok = True
    for name, D, N, G in graphs:
        C = cost_vec(N, sorted(G.edges()))
        E2 = (N*D/2.0)**2  # ||C||^2
        for p in [2, 3]:
            M = 24 if N == 6 else 16
            for jj in range(2*p):
                kind = 'beta' if jj < p else 'gamma'
                idx = jj % p
                Fs = []; Gs = []
                for _ in range(M):
                    bs = rng.uniform(0, 2*np.pi, p)
                    gs = rng.uniform(0, 2*np.pi, p)
                    F, Gr, _ = var_param_D(N, D, C, p, kind, idx, bs, gs)
                    Fs.append(F); Gs.append(Gr)
                    if F > E2 + 1e-8*max(1, E2):
                        p1_ok = False
                        record('P1_pointwise_upper', False,
                               f'{name} N={N} p={p} {kind}_{idx+1} F={F} > {E2}')
                    if Gr + 1e-8 < F:
                        p3_ok = False
                        record('P3_grad_ge_var', False,
                               f'{name} N={N} p={p} {kind}_{idx+1} G={Gr} < F={F}')
                Fs = np.array(Fs); Gs = np.array(Gs)
                meanF = float(Fs.mean())
                meanF2 = float((Fs**2).mean())
                ratio = meanF2/(meanF**2)
                frac = float(np.mean(Fs >= 0.5*meanF))
                bound_rt = meanF/(N*N*D*D)
                if meanF2 > E2*meanF + 1e-6*max(1.0, E2*meanF):
                    p2_ok = False
                    record('P2_second_moment', False,
                           f'{name} N={N} p={p} {kind}_{idx+1} E[F²]={meanF2} > E²E[F]={E2*meanF}')
                if frac + 1e-9 < bound_rt:
                    p4_ok = False
                    record('P4_PZ', False,
                           f'{name} N={N} p={p} {kind}_{idx+1} frac={frac} < {bound_rt}')
                ev = Fs >= 0.5*meanF
                if not np.all(Gs[ev] + 1e-8 >= 0.5*meanF):
                    p3_ok = False
                    record('P3_grad_ge_var', False,
                           f'{name} N={N} p={p} {kind}_{idx+1} G<threshold on PZ event')
                out['rows'].append(dict(
                    name=name, D=D, N=N, p=p, kind=kind, idx=idx+1,
                    mean=meanF, mean_over_N2=meanF/(N*N), mean2=meanF2,
                    ratio=ratio, pz_frac=frac, pz_bound=bound_rt,
                    maxF=float(Fs.max()), E2=float(E2)))
    if p1_ok:
        record('P1_pointwise_upper', True, '所有采样点 F_j ≤ N²D²/4')
    if p2_ok:
        record('P2_second_moment', True, '所有方向样本满足 E[F_j²] ≤ (N²D²/4) E[F_j]')
    if p3_ok:
        record('P3_grad_ge_var', True, '所有采样点 G_j ≥ F_j，且 PZ 事件上 G_j ≥ mean/2')
    if p4_ok:
        record('P4_PZ', True, '所有方向样本分位数 ≥ E[F_j]/(N²D²)')

    out['criteria'] = crit
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
