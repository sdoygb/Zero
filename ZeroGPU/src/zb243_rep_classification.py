#!/usr/bin/env python3
"""Zb243：双拷贝固定空间的表示论分类（直接固定空间维数 vs 张量平方重数）。"""
import json, sys, time
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb243_rep_classification.json'


def hplus_ops(N, G):
    d = 1 << N
    Cvec = cost_vec(N, sorted(G.edges()))
    C = np.diag(np.array([float(x) for x in Cvec]))
    B = np.zeros((d, d))
    for i in range(d):
        for j in range(N):
            B[i ^ (1 << j), i] += 1
    X = np.array([[0, 1], [1, 0]], float)
    P = np.array([[1.0]])
    for _ in range(N):
        P = np.kron(P, X)
    ev, U = np.linalg.eigh(P)
    U = U[:, ev > 0.5]
    return U.T @ C @ U, U.T @ B @ U


def block_fixdim(Cp, Bp, t=0.731, tol=1e-7):
    """Fix(T) 的维数：在 Z=HC+tHB 的本征块内解 [HC,X]=[HB,X]=0。"""
    a = Cp.shape[0]; m = a * a
    I = np.eye(a)
    HC = np.kron(Cp, I) + np.kron(I, Cp)
    HB = np.kron(Bp, I) + np.kron(I, Bp)
    Z = HC + t * HB
    ev, V = np.linalg.eigh(Z)
    hc = V.T @ HC @ V; hb = V.T @ HB @ V
    groups = []; cur = []
    for i, e in enumerate(ev):
        if cur and abs(e - ev[cur[0]]) > tol:
            groups.append(cur); cur = []
        cur.append(i)
    if cur:
        groups.append(cur)
    cols = []
    for g in groups:
        for i in g:
            for j in g:
                X = np.zeros((m, m)); X[i, j] = 1.0
                Y1 = hc @ X - X @ hc
                Y2 = hb @ X - X @ hb
                cols.append(np.concatenate([Y1.ravel(), Y2.ravel()]))
    Bmat = np.array(cols).T
    s = np.linalg.svd(Bmat, compute_uv=False)
    thr = max(max(Bmat.shape) * np.finfo(float).eps * s[0], 1e-9)
    rank = int(np.sum(s > thr))
    return len(cols) - rank, len(cols)


def main():
    out = {'abstract': [], 'graphs': [], 'criteria': [], 'ok': True}
    tlist = [0.731, 1.123, 0.377]

    def rec(name, cond, detail):
        nonlocal out
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            out['ok'] = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # 抽象表示论例子（直接维数 vs 公式 sum m_nu^2）
    Jz = np.diag([1., 0., -1.])
    Jx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], float) / np.sqrt(2)
    Cg = np.diag([1., 2., 3.])
    Bg = np.array([[0, 1, 2], [1, 0, 3], [2, 3, 0]], float)
    Z3 = np.zeros((3, 3)); Z1 = np.zeros((1, 1))
    examples = [
        ('spin1_sl2', Jz, Jx, 3, 'V_2 tensor V_2 = V_4+V_2+V_0, three multiplicity-1 irreps'),
        ('gl3_standard', Cg, Bg, 2, 'standard V of gl3: Sym^2 V + Lambda^2 V'),
        ('two_copies_gl3', np.block([[Cg, Z3], [Z3, Cg]]),
         np.block([[Bg, Z3], [Z3, Bg]]), 32, 'V=W+W of gl3: two irreps, multiplicity space dim4 each'),
        ('spin1_plus_trivial', np.block([[Jz, np.zeros((3, 1))], [np.zeros((1, 3)), Z1]]),
         np.block([[Jx, np.zeros((3, 1))], [np.zeros((1, 3)), Z1]]), 14, 'V_2+trivial: m(V_4),m(V_2),m(V_0)=1,3,2'),
        ('u1_weights_012', np.diag([0., 1., 2.]), np.zeros((3, 3)), 19, 'weights 0,1,2: sum multiplicities squared=1+4+9+4+1'),
    ]
    for name, C, B, pred, why in examples:
        dims = [block_fixdim(C, B, t=t)[0] for t in tlist]
        out['abstract'].append(dict(name=name, predicted=pred, dims=dims, why=why))
        print(f'{name}: direct dims {dims}, predicted {pred}', flush=True)
        rec('ABS_' + name, all(d == pred for d in dims), f'predicted {pred}, dims {dims}')

    # N=4 图：直接维数（只作数值记录，t 稳定性）
    graphs = [
        ('K4', nx.complete_graph(4)),
        ('C4', nx.cycle_graph(4)),
        ('P4', nx.path_graph(4)),
        ('K4_minus_edge', nx.Graph([(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)])),
    ]
    for name, G in graphs:
        Cp, Bp = hplus_ops(4, G)
        dims = [block_fixdim(Cp, Bp, t=t)[0] for t in tlist]
        out['graphs'].append(dict(name=name, N=4, a=8, dims=dims))
        print(f'graph {name}: Fix dims {dims}', flush=True)
        rec('GRAPH_' + name + '_stable', len(set(dims)) == 1, f'dims across t {dims}')

    # N=6 asym（C_L 已知 Lie dim=1024）：验证 I 与 F 都在 Fix(T) 中
    N = 6; edges = [(0, 2), (0, 4), (1, 2), (1, 5), (2, 4), (2, 5), (3, 5), (4, 5)]
    G = nx.Graph(); G.add_edges_from(edges)
    Cp, Bp = hplus_ops(N, G); a = Cp.shape[0]; m = a * a
    I = np.eye(a)
    HC = np.kron(Cp, I) + np.kron(I, Cp)
    HB = np.kron(Bp, I) + np.kron(I, Bp)
    F = np.zeros((m, m))
    for i in range(a):
        for j in range(a):
            F[j * a + i, i * a + j] = 1.0
    rI = max(np.linalg.norm(HC @ np.eye(m) - np.eye(m) @ HC),
             np.linalg.norm(HB @ np.eye(m) - np.eye(m) @ HB))
    rF = max(np.linalg.norm(HC @ F - F @ HC), np.linalg.norm(HB @ F - F @ HB))
    out['n6_asym'] = dict(a=a, residual_I=float(rI), residual_F=float(rF))
    print(f'N6 asym a={a}: residual I={rI:.2e}, F={rF:.2e}', flush=True)
    rec('N6_I_fixed', rI < 1e-10, f'residual {rI:.2e}')
    rec('N6_F_fixed', rF < 1e-10, f'residual {rF:.2e}')

    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', out['ok'])
    print('PASS' if out['ok'] else 'FAIL')


if __name__ == '__main__':
    main()
