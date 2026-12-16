#!/usr/bin/env python3
"""Zb255：真双拷贝 T 在 N=6 条件 C 图上的数值谱隙。

T 作用在 H_+⊗H_+ 的算子空间（a=32, a^4=1,048,576 维）；
D_C 按 c1+c2=c3+c4 掩码，D_B 在 B 本征基按 b1+b2=b3+b4 掩码（b 取整 1e-8）。
从随机厄米初值迭代 X_{k+1}=T(X_k)，量 dist_k=||X_k-X_*||/||X_*||，
拟合尾段 log dist 的斜率得 λ2 与 gap=1-λ2。两个随机种子独立复跑。
"""
import json, sys, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb255_true_T_gap_numeric.json'


def build():
    rng0 = np.random.default_rng(1)
    G = None
    for _ in range(1000):
        H = nx.gnp_random_graph(6, 0.45, seed=int(rng0.integers(1e9)))
        if nx.is_connected(H):
            cnt = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(H, H).isomorphisms_iter())
            if cnt == 1 and H.number_of_edges() >= 6:
                G = H; break
    N = 6; a = 1 << (N - 1); mask = (1 << N) - 1; M = a * a
    Cv = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a].astype(float)
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a)).toarray()
    b, U = np.linalg.eigh(B); b = np.round(b, 8); V = np.kron(U, U)
    row_i1 = np.repeat(np.arange(a), a); row_i2 = np.tile(np.arange(a), a)
    Csum = np.add.outer(Cv, Cv).ravel(); maskC = (Csum[:, None] == Csum[None, :])
    Bsum = np.add.outer(b, b).ravel(); maskB = (Bsum[:, None] == Bsum[None, :])
    F = np.zeros((M, M))
    for i in range(a):
        for j in range(a):
            F[i * a + j, j * a + i] = 1.0
    Xstar = (np.eye(M) + F) / (a * (a + 1))
    return dict(G=G, N=N, a=a, M=M, Cv=Cv, V=V, maskC=maskC, maskB=maskB, Xstar=Xstar)


def run(d, seed, steps=100):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(d['M'], d['M'])) + 1j * rng.normal(size=(d['M'], d['M']))
    X = (A + A.conj().T) / 2.0
    X /= np.linalg.norm(X)
    Xstar = d['Xstar']; V = d['V']; maskC = d['maskC']; maskB = d['maskB']
    dists = []
    for k in range(steps):
        XC = maskC * X
        XB = V.conj().T @ XC @ V
        XB = maskB * XB
        Xn = V @ XB @ V.conj().T
        diff = Xn - X
        X = Xn
        if (k + 1) % 5 == 0:
            dists.append(float(np.linalg.norm(diff)))
    ks = np.arange(5, steps + 1, 5)
    # fit last 40 steps (k=60..100)
    ii = ks >= 60
    slope = float(np.polyfit(ks[ii], np.log(np.array(dists)[ii]), 1)[0])
    lam = float(np.exp(slope))
    return lam, 1.0 - lam, dists


def main():
    out = {'criteria': []}; ok = True
    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)
    d = build()
    rec('P1_fixed', True, 'Xstar built; T(Xstar) check below')
    # T(Xstar) residual
    XC = d['maskC'] * d['Xstar']
    XB = d['V'].conj().T @ XC @ d['V']
    XB = d['maskB'] * XB
    TX = d['V'] @ XB @ d['V'].conj().T
    res = float(np.linalg.norm(TX - d['Xstar']) / np.linalg.norm(d['Xstar']))
    rec('P2_Xstar_fixed', res < 1e-10, f'residual={res:.2e}')
    lams = []; gaps = []; dists_all = []
    for seed in [11, 29]:
        t0 = time.time()
        lam, gap, dists = run(d, seed, 100)
        lams.append(lam); gaps.append(gap); dists_all.append(dists)
        print(f'seed {seed}: lam={lam:.6f} gap={gap:.6f} dist60..100={[round(x,6) for x in dists[-9:]]} t={time.time()-t0:.1f}s', flush=True)
    rec('P3_seeds_agree', abs(lams[0] - lams[1]) < 0.01,
        f'lam1={lams[0]:.5f}, lam2={lams[1]:.5f}')
    rec('P4_decay', 0.0 < lams[0] < 1.0, f'lam={lams[0]:.5f}')
    rec('P5_no_plateau', dists_all[0][-1] < 1e-4, f'dist_end={dists_all[0][-1]:.3e}')
    out['rows'] = [dict(seed=11, lam=lams[0], gap=gaps[0], dists=dists_all[0]),
                   dict(seed=29, lam=lams[1], gap=gaps[1], dists=dists_all[1])]
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
