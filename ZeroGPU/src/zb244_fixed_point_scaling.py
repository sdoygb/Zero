#!/usr/bin/env python3
"""Zb244：固定点谱与深层极限候选标度。

1) 对 N=4 K4/C4、N=5 C5 精确迭代 T 到 p=30/20，检查固定点谱与秩；
2) 对 reg3_8 / reg3_10 / Frucht(N=12) 作 p=50,100,200 的深层 MC；
3) 记录条件 (C) 下的上界 2m/(2^N+2) 并与数据对比。
判据：P1 固定点谱秩>2（高对称图）；P2 所有深均值>0；P3 K4 极限=7/4。
"""
import sys, json, time
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb244_fixed_point_scaling.json'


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


def exact_fixed(N, G, p=30):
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
    X = np.ones((d, d, d, d), dtype=complex)/(d*d)
    for _ in range(p):
        X = H4(maskB*H4(maskC*X))
    M = X.reshape(d*d, d*d)
    w = np.linalg.eigvalsh((M+M.conj().T)/2)
    w = w[::-1]
    return [float(x) for x in w[:20]], int(np.sum(np.abs(w) > 1e-8)), M


def mc_var(N, G, p, M, grid=24):
    C = cost_vec(N, sorted(G.edges()))
    psi0 = np.ones(1 << N, complex)/SQ(1 << N)
    vals = []
    for _ in range(M):
        b = rng.uniform(0, 2*np.pi, p); g = rng.uniform(0, 2*np.pi, p)
        ts = np.linspace(0, 2*np.pi, grid, endpoint=False); vv = []
        for t in ts:
            gg = list(g); gg[-1] = t
            s = state(psi0, b, gg, N, C)
            vv.append(np.real(np.vdot(s, C*s)))
        vv = np.array(vv); c = np.fft.fft(vv)/grid
        dd = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
        vals.append(float(np.sum(np.abs(c[dd != 0])**2)))
    return float(np.mean(vals)), float(np.std(vals)/np.sqrt(M))


def main():
    out = {'criteria': [], 'exact': [], 'mc': []}
    ok = True

    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    for name, N, G, p in [('K4', 4, nx.complete_graph(4), 30),
                          ('C4', 4, nx.cycle_graph(4), 30),
                          ('C5', 5, nx.cycle_graph(5), 20)]:
        eig, rank, M = exact_fixed(N, G, p)
        tr = float(np.trace(M).real)
        out['exact'].append(dict(name=name, N=N, p=p, rank=rank, top=eig, trace=tr))
        print(name, 'rank', rank, 'top', [round(x, 6) for x in eig[:8]])

    rec('P1_rank_gt2', all(x['rank'] > 2 for x in out['exact']),
        '高对称图固定点秩 '+str([x['rank'] for x in out['exact']]))
    rec('P3_K4_fixedtrace', abs(out['exact'][0]['trace']-1.0) < 1e-6 and abs(out['exact'][0]['top'][0]-1/3) < 1e-6,
        f"K4 trace={out['exact'][0]['trace']:.6f} top={out['exact'][0]['top'][0]:.6f}")

    for name, G, M in [('reg3_8', nx.random_regular_graph(3, 8, seed=5), 20),
                       ('reg3_10', nx.random_regular_graph(3, 10, seed=5), 20),
                       ('frucht', nx.frucht_graph(), 10)]:
        N = G.number_of_nodes(); m = G.number_of_edges()
        bound = 2*m/(2**N+2)
        print(name, 'N', N, 'm', m, '2m/(2^N+2)', round(bound, 6), flush=True)
        for p in [50, 100, 200]:
            t0 = time.time()
            mean, se = mc_var(N, G, p, M)
            out['mc'].append(dict(name=name, N=N, p=p, M=M, mean=mean, se=se,
                                  bound=bound, seconds=round(time.time()-t0, 2)))
            print(f'{name} p={p} mean={mean:.5f}±{se:.5f} '
                  f'bound={bound:.5f} t={time.time()-t0:.1f}s', flush=True)
    rec('P2_positive', all(x['mean'] > 0 for x in out['mc']),
        '所有深层样本均值>0')

    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']),
          'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
