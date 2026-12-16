#!/usr/bin/env python3
"""Zb246：N=4 全部 6 张连通图的真双拷贝谱隙与单拷贝投影谱隙对比。"""
import json, sys, time
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb246_true_gap_n4.json'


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


def block_null_basis(Cp, Bp, t=0.731, tol=1e-7):
    a = Cp.shape[0]; m = a * a; I = np.eye(a)
    HC = np.kron(Cp, I) + np.kron(I, Cp)
    HB = np.kron(Bp, I) + np.kron(I, Bp)
    ev, V = np.linalg.eigh(HC + t * HB)
    hc = V.T @ HC @ V; hb = V.T @ HB @ V
    groups = []; cur = []
    for i, e in enumerate(ev):
        if cur and abs(e - ev[cur[0]]) > tol:
            groups.append(cur); cur = []
        cur.append(i)
    if cur:
        groups.append(cur)
    cols = []; mats = []
    for g in groups:
        for i in g:
            for j in g:
                X = np.zeros((m, m)); X[i, j] = 1.0
                Xo = V @ X @ V.T
                Y1 = hc @ X - X @ hc; Y2 = hb @ X - X @ hb
                cols.append(np.concatenate([Y1.ravel(), Y2.ravel()]))
                mats.append(Xo)
    Bmat = np.array(cols).T
    _, s, Vt = np.linalg.svd(Bmat, full_matrices=False)
    rank = int(np.sum(s > max(max(Bmat.shape) * np.finfo(float).eps * s[0], 1e-9)))
    ns = Vt[rank:].T
    return [sum(ns[i, k] * mats[i] for i in range(len(mats))) for k in range(ns.shape[1])]


def make_T(Cp, Bp):
    a = Cp.shape[0]; m = a * a; I = np.eye(a)

    def pinching(H):
        ev, U = np.linalg.eigh(H)
        mask = np.zeros((m, m), bool)
        for e in np.unique(np.round(ev, 10)):
            idx = np.where(np.abs(ev - e) < 1e-7)[0]
            mask[np.ix_(idx, idx)] = True
        return U, mask

    UF, mc = pinching(np.kron(Cp, I) + np.kron(I, Cp))
    UB, mb = pinching(np.kron(Bp, I) + np.kron(I, Bp))

    def T(X):
        Y = UF.T @ X @ UF; Y = Y * mc; Y = UF @ Y @ UF.T
        Z = UB.T @ Y @ UB; Z = Z * mb; Z = UB @ Z @ UB.T
        return Z
    return T


def true_gap(Cp, Bp, iters=800):
    basis = block_null_basis(Cp, Bp)
    T = make_T(Cp, Bp)
    m = Cp.shape[0] ** 2
    Q = []
    for B in basis:
        v = B.reshape(-1).copy()
        for u in Q:
            v -= np.vdot(u, v) * u
        n = np.linalg.norm(v)
        if n > 1e-8:
            Q.append(v / n)
    rng = np.random.default_rng(1)
    X = rng.normal(size=(m, m)); X = (X + X.T) / 2

    def proj(X):
        v = X.reshape(-1).copy()
        for u in Q:
            v -= np.vdot(u, v) * u
        return v.reshape(m, m)

    X = proj(X); X /= np.linalg.norm(X)
    ns = []
    for _ in range(iters):
        Y = T(X); n = np.linalg.norm(Y); ns.append(n)
        X = Y / n; X = proj(X); X /= np.linalg.norm(X)
    return float(np.mean(ns[-40:])), len(Q)


def single_gap(Cp, Bp):
    a = Cp.shape[0]
    evC, UC = np.linalg.eigh(Cp)
    evB, UB = np.linalg.eigh(Bp)
    mc = np.zeros((a, a), bool); mb = np.zeros((a, a), bool)
    for e in np.unique(np.round(evC, 10)):
        idx = np.where(np.abs(evC - e) < 1e-7)[0]; mc[np.ix_(idx, idx)] = True
    for e in np.unique(np.round(evB, 10)):
        idx = np.where(np.abs(evB - e) < 1e-7)[0]; mb[np.ix_(idx, idx)] = True

    def T1(X):
        Y = UC.T @ X @ UC; Y = Y * mc; Y = UC @ Y @ UC.T
        Z = UB.T @ Y @ UB; Z = Z * mb; Z = UB @ Z @ UB.T
        return Z

    d = a * a
    M = np.zeros((d, d))
    for i in range(a):
        for j in range(a):
            E = np.zeros((a, a)); E[i, j] = 1.0
            M[:, i * a + j] = T1(E).reshape(-1)
    ev = np.real(np.linalg.eigvals(M))
    lam2 = max([x for x in ev if x < 1 - 1e-6], default=0.0)
    return float(lam2)


def main():
    graphs = [
        ('K4', nx.complete_graph(4)),
        ('diamond', nx.Graph([(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)])),
        ('C4', nx.cycle_graph(4)),
        ('paw', nx.Graph([(0, 1), (1, 2), (2, 0), (2, 3)])),
        ('star', nx.star_graph(3)),
        ('P4', nx.path_graph(4)),
    ]
    out = {'rows': [], 'criteria': [], 'ok': True}

    def rec(name, cond, detail):
        nonlocal out
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            out['ok'] = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    for name, G in graphs:
        t0 = time.time()
        Cp, Bp = hplus_ops(4, G)
        lam_true, fixdim = true_gap(Cp, Bp)
        lam_single = single_gap(Cp, Bp)
        gap_true = 1 - lam_true; gap_single = 1 - lam_single
        out['rows'].append(dict(name=name, m=G.number_of_edges(), fixdim=fixdim,
                                lam2_true=lam_true, gap_true=gap_true,
                                lam2_single=lam_single, gap_single=gap_single,
                                diff_abs=abs(gap_true - gap_single),
                                seconds=round(time.time() - t0, 1)))
        print(f'{name}: Fixdim={fixdim} true lam2={lam_true:.9f} gap={gap_true:.9f} '
              f'single lam2={lam_single:.9f} gap={gap_single:.9f} '
              f'diff={abs(gap_true-gap_single):.6f} t={time.time()-t0:.1f}s', flush=True)
        if not (0 < lam_true < 1 and 0 < lam_single < 1):
            out['ok'] = False
        rec(name + '_true_lt1', lam_true < 1 - 1e-6, f'gap={gap_true:.6f}')
        rec(name + '_diff', abs(gap_true - gap_single) > 0.05,
            f'true gap={gap_true:.6f}, single gap={gap_single:.6f}')

    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', out['ok'])
    print('PASS' if out['ok'] else 'FAIL')


if __name__ == '__main__':
    main()
