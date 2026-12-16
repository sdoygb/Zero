#!/usr/bin/env python3
"""Zb252：单拷贝交替投影 T_tilde 的数值收敛率（不是双拷贝通道 T）。

T_tilde 在单拷贝 H_+ 算子空间上：D_C 按 C_+ 等本征值块投影，
D_B 按 B_+ 等本征值块投影。它与 Zb242 的双拷贝通道 T（定义在
H⊗H 的 d^4 维算子空间，按 c1-c2=c3-c4 与 b1-b2=b3-b4 掩码）不同。
本脚本数值只描述 T_tilde，不能作为 T 的谱隙。
控制组：Zb249 的 N=7 失败图（T_tilde 固定空间含非标量，范数平台 >0）。
"""
import sys, json, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb252_t_gap_numeric.json'


def build(N, G):
    d = 1 << N; a = d // 2; mask = d - 1
    Cv = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a]
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a)).toarray()
    return Cv, B


def run(name, N, G, iters):
    Cv, B = build(N, G)
    a = len(Cv)
    ev, U = np.linalg.eigh(B)
    bv = np.round(ev, 8)
    groups = {}
    for j, v in enumerate(bv):
        groups.setdefault(float(v), []).append(j)
    maskB = np.zeros((a, a), bool)
    for arr in groups.values():
        arr = np.array(arr)
        maskB[np.ix_(arr, arr)] = True
    maskC = (Cv[:, None] == Cv[None, :])
    rng = np.random.default_rng(7)
    X = rng.normal(size=(a, a)) * maskC
    X -= np.trace(X) / a * np.eye(a)
    norm0 = np.linalg.norm(X)
    norms = []
    t0 = time.time()
    for k in range(iters):
        Y = U.T @ X @ U
        Y = Y * maskB
        X = U @ Y @ U.T
        X = X * maskC
        X -= np.trace(X) / a * np.eye(a)
        if (k + 1) % 10 == 0:
            norms.append((k + 1, float(np.linalg.norm(X) / norm0)))
    # fit log norm on second half of trajectory
    ks = np.array([k for k, v in norms if v > 1e-14], dtype=float)
    vs = np.array([v for k, v in norms if v > 1e-14], dtype=float)
    kf = ks[len(ks)//2:]; vf = vs[len(vs)//2:]
    if len(kf) >= 3 and np.all(vf > 0):
        slope, _ = np.polyfit(kf, np.log(vf), 1)
        lam = float(np.exp(slope))
    else:
        lam = 1.0
    print(name, f'a={a} time={time.time()-t0:.1f}s lambda2={lam:.4f} gap={1-lam:.4f} '
          f'norms={[(k, round(v,4)) for k,v in norms[-3:]]}', flush=True)
    return dict(name=name, N=N, a=a, iters=iters, lambda2=lam, gap=1.0 - lam,
                norms=norms, seconds=round(time.time() - t0, 1))


def main():
    rows = []
    # condition-C small graph: asymmetric 6-vertex graph (from Zb249 style search)
    rng = np.random.default_rng(1)
    asym6 = None
    for _ in range(1000):
        G = nx.gnp_random_graph(6, 0.45, seed=int(rng.integers(1e9)))
        if nx.is_connected(G):
            cnt = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
            if cnt == 1 and G.number_of_edges() >= 6:
                asym6 = G; break
    rows.append(run('asym6', 6, asym6, 100))
    # condition-C candidate G* N=12 seed3
    rows.append(run('Gstar_seed3', 12, nx.random_regular_graph(3, 12, seed=3), 100))
    # control: N=7 Zb249 failing graph (fixed space non-scalar)
    G7 = nx.Graph(); G7.add_nodes_from(range(7))
    G7.add_edges_from([(0,1),(0,2),(0,5),(1,2),(1,4),(1,6),(2,3),(3,4)])
    rows.append(run('G7_failC', 7, G7, 100))
    out = {'rows': rows}
    json.dump(out, open(OUT, 'w'), indent=1)
    print('saved', OUT)


if __name__ == '__main__':
    main()
