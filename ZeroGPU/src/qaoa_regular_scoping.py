#!/usr/bin/env python3
"""3-正则随机图上的谱功率扫描（为 Zb224 §4.5 的下界定理做标定）。

量：末层 gamma_p 的谱功率 Var_gamma[C]（不归一）、状态 |phi> 的 C-方差（铺展）、
谱支撑、比值 Var[dC]/Var[C]。看 Var_gamma[C] 随 N、p 的标度。
"""
import numpy as np, json, sys, os
import networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qaoa_shallow_ladder import cost_vals, mixer_apply, phase

def cost_at(psi0, C, betas, gammas, N, l, gv):
    psi = psi0.copy()
    for k in range(len(betas)):
        gg = gammas[k] if k != l else gv
        psi = phase(psi, gg, C)
        psi = mixer_apply(psi, betas[k], N)
    return float(np.sum(np.abs(psi)**2 * C))

def spectrum(N, C, betas, gammas, l, grid=128):
    g = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = np.array([cost_at(np.ones(2**N, complex)/np.sqrt(2**N), C, betas, gammas, N, l, gv) for gv in g])
    c = np.fft.fft(vals)/grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    p2 = np.abs(c)**2
    mask = (d != 0) & (p2 > 1e-10*max(p2.max(), 1e-300))
    return float(np.sum(p2[mask])), float(np.sum(d[mask]**2*p2[mask])), sorted(set(np.abs(d[mask]).tolist()))

def state_spread(N, C, betas, gammas):
    psi = np.ones(2**N, complex)/np.sqrt(2**N)
    for b, g in zip(betas, gammas):
        psi = phase(psi, g, C)
        psi = mixer_apply(psi, b, N)
    p = np.abs(psi)**2
    mean = float(np.sum(p*C))
    return float(np.sum(p*C*C) - mean*mean)

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    rows = []
    for N in [6, 8, 10, 12]:
        for trial in range(5):
            G = nx.random_regular_graph(3, N, seed=int(rng.integers(1e9)))
            edges = sorted(G.edges())
            C = cost_vals(N, edges)
            for p in [1, 2, 3]:
                betas = rng.uniform(0, 2*np.pi, p)
                gammas = rng.uniform(0, 2*np.pi, p)
                varC, varD, supp = spectrum(N, C, betas, gammas, p-1)
                # state spread after p-1 layers (before last gamma)
                spread = state_spread(N, C, betas[:p-1], gammas[:p-1]) if p > 1 else float(np.var(C))
                rows.append(dict(N=N, trial=trial, p=p, varC=varC, varD=varD, spread=spread,
                                 ratio=varD/max(varC,1e-300), supp=supp))
    import collections
    for N in [6,8,10,12]:
        for p in [1,2,3]:
            rs = [r for r in rows if r['N']==N and r['p']==p]
            print(f"N={N:2d} p={p}: VarC={np.mean([r['varC'] for r in rs]):.3g}±{np.std([r['varC'] for r in rs]):.2g} "
                  f"ratio={np.mean([r['ratio'] for r in rs]):.2f} spread={np.mean([r['spread'] for r in rs]):.3g} "
                  f"supp={sorted(set().union(*[set(r['supp']) for r in rs]))[:8]}")
    json.dump(rows, open('ZeroGPU/results/qaoa_regular_scoping.json','w'), indent=1)
    print('saved')
