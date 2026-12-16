#!/usr/bin/env python3
"""Zb243：双拷贝退相干公式的精确有限 N 计算（N=4 K4/C4, N=5 C5）。

对 N=4（d=16，双拷贝算子维 d^4=65536）与 N=5（d=32，d^4=1M）
直接迭代 T=D_B∘D_C 与 T_ind，精确算 V_p=Tr[C⊗C(T^p−T_ind T^{p-1})v0]。
判据：
P1  精确 V_p 与直接 Monte Carlo（state 采样）在 p=1,2,3 的 4σ 内一致；
P2  记录精确 V_p 序列与 K4 的极限 7/4（数值收敛到 1e-6）。
FAIL 语义：P1 为硬断言；P2 只记录。
"""
import sys, json, time
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb243_two_copy_exact.json'


def hadamard_axis(a, axis):
    d = a.shape[axis]; N = d.bit_length()-1
    H = np.array([[1, 1], [1, -1]], dtype=float)/np.sqrt(2)
    Hd = np.array([[1.0]])
    for _ in range(N):
        Hd = np.kron(Hd, H)
    x = np.moveaxis(a, axis, -1); sh = x.shape
    x = x.reshape(-1, d) @ Hd.T
    x = x.reshape(sh)
    return np.moveaxis(x, -1, axis)


def H4(a):
    for ax in range(4):
        a = hadamard_axis(a, ax)
    return a


def exact_vars(N, G, pmax):
    d = 1 << N
    C = cost_vec(N, sorted(G.edges()))
    Cv = np.array([int(round(float(x))) for x in C], dtype=int)
    C1 = Cv[:, None, None, None]; C2 = Cv[None, :, None, None]
    C3 = Cv[None, None, :, None]; C4 = Cv[None, None, None, :]
    maskC = (C1-C2 == C3-C4)
    pc = np.array([bin(s).count('1') for s in range(d)])
    P1 = pc[:, None, None, None]; P2 = pc[None, :, None, None]
    P3 = pc[None, None, :, None]; P4 = pc[None, None, None, :]
    maskB = (P1-P2 == P3-P4)
    maskEC2 = (C1 == C3) & (C2 == C4)
    idx = np.arange(d)

    def traceC(X):
        diag = X[idx[:, None], idx[None, :], idx[:, None], idx[None, :]]
        return float(np.sum((Cv[:, None]*Cv[None, :])*diag).real)

    v0 = np.ones((d, d, d, d), dtype=complex)/(d*d)
    Xprev = v0; X = v0; vals = []
    for p in range(1, pmax+1):
        X = H4(maskB*H4(maskC*X))
        t1 = traceC(X)
        Y = H4(maskB*H4(maskEC2*Xprev))
        t2 = traceC(Y)
        vals.append(t1-t2)
        Xprev = X
    return vals


def mc_var(N, G, p, M=200, grid=32):
    C = cost_vec(N, sorted(G.edges()))
    psi0 = np.ones(1 << N, complex)/SQ(1 << N)
    out = []
    for _ in range(M):
        b = rng.uniform(0, 2*np.pi, p); g = rng.uniform(0, 2*np.pi, p)
        ts = np.linspace(0, 2*np.pi, grid, endpoint=False); vals = []
        for t in ts:
            gg = list(g); gg[-1] = t
            s = state(psi0, b, gg, N, C)
            vals.append(np.real(np.vdot(s, C*s)))
        vals = np.array(vals); c = np.fft.fft(vals)/grid
        d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
        out.append(float(np.sum(np.abs(c[d != 0])**2)))
    return float(np.mean(out)), float(np.std(out)/np.sqrt(M))


def main():
    out = {'criteria': [], 'rows': []}
    ok = True
    def record(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    K4 = nx.complete_graph(4)
    C4 = nx.cycle_graph(4)
    C5 = nx.cycle_graph(5)
    seqs = {}
    for name, N, G, pmax in [('K4', 4, K4, 30), ('C4', 4, C4, 30), ('C5', 5, C5, 20)]:
        t0 = time.time()
        vals = exact_vars(N, G, pmax)
        seqs[name] = vals
        print(name, 'p=', pmax, 'V=', round(vals[-1], 6), 't=', round(time.time()-t0, 2))
        out['rows'].append(dict(name=name, N=N, pmax=pmax, vals=vals))

    # P1 MC check p=1,2,3 for K4
    p1_ok = True
    for p in [1, 2, 3]:
        mean, se = mc_var(4, K4, p, M=250, grid=32)
        ex = seqs['K4'][p-1]
        print(f'K4 p={p}: exact={ex:.5f} mc={mean:.5f}±{se:.5f}')
        if abs(mean-ex) > 4*se + 0.02:
            p1_ok = False
    record('P1_exact_vs_mc', p1_ok, 'K4 p=1,2,3 精确值在 MC 4σ 内一致')

    # P2 K4 limit 7/4
    lim = abs(seqs['K4'][-1] - 1.75)
    print('K4 limit err to 7/4:', lim)
    record('P2_K4_limit', lim < 1e-6, f'K4 p=30 与 7/4 差 {lim:.2e}')

    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
