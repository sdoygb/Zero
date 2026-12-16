#!/usr/bin/env python3
"""Zb247：Frucht 图（N=12, aut=1）条件 C 的精确反例证书。

构造 C=Σ ZZ, B=Σ X 在 H_+ 上的限制；取 A=C+0.731 B 的简单谱本征基，
在 C,B 耦合图中找到孤立本征矢，提取全空间 64 点 ±1/8 的支撑，
用整数计数精确验证 C v = -2 v 与 B v = 0。
判据 P1 aut(Frucht)=1；P2 A 简单谱；P3 耦合图分量 [2047,1]；
P4 支撑 64 点且等幅；P5 C v=-2v 精确；P6 B v=0 精确；P7 v∈H_+。
"""
import sys, json, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb247_frucht_condition_c_counterexample.json'


def main():
    out = {'criteria': []}
    ok = True
    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    N = 12; G = nx.frucht_graph(); d = 1 << N; a = d // 2; mask = d - 1
    aut = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
    rec('P1_frucht_aut1', aut == 1, f'aut={aut}')

    Cvec = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)
    Cv = Cvec[:a].astype(float)
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a))
    t = 0.731
    A = np.diag(Cv) + t * B.toarray()
    ev, U = np.linalg.eigh(A)
    mingap = float(np.min(np.diff(ev)))
    rec('P2_simple_spectrum', mingap > 1e-7, f'min_gap={mingap:.3e}')

    CT = U.T @ (Cv[:, None] * U)
    BT = U.T @ (B @ U)
    tol = 1e-8
    M = (np.abs(CT) > tol) | (np.abs(BT) > tol)
    Gg = nx.from_numpy_array(M)
    comps = [len(c) for c in nx.connected_components(Gg)]
    rec('P3_isolated_component', sorted(comps, reverse=True) == [2047, 1],
        f'components={sorted(comps, reverse=True)}')

    iso = [list(c)[0] for c in nx.connected_components(Gg) if len(c) == 1][0]
    v = U[:, iso]
    reps = [x for x in range(a) if abs(v[x]) > 1e-8]
    full = {}
    for x in reps:
        s = int(np.sign(v[x]))
        full[x] = s; full[x ^ mask] = s
    rec('P4_support64', len(full) == 64 and len(reps) == 32,
        f'full support={len(full)}, reps={len(reps)}')
    amps = np.array([abs(v[x]) for x in reps])
    rec('P4_equal_amp', np.max(np.abs(amps - 1/np.sqrt(32))) < 1e-7,
        f'amp err={np.max(np.abs(amps-1/np.sqrt(32))):.2e}')

    c_ok = all(Cvec[x] == -2 for x in full)
    rec('P5_C_eigen', c_ok, 'C_x=-2 for all support')
    bad = 0
    for z in range(d):
        s = 0
        for i in range(N):
            x = z ^ (1 << i)
            if x in full:
                s += full[x]
        if s != 0:
            bad += 1
    rec('P6_B_annihilates', bad == 0, f'bad targets={bad}')
    hp = all((x ^ mask) in full and full[x] == full[x ^ mask] for x in full)
    rec('P7_parity_plus', hp, 'support closed under complement with equal signs')

    out['support'] = sorted(full.keys())
    out['signs'] = [full[x] for x in out['support']]
    out['isolated_eigenvalue'] = float(ev[iso])
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
