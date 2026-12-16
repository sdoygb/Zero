#!/usr/bin/env python3
"""低深度 QAOA 甜点问题的四缺口扫描（Zb224 之后）。

输出：
 A. p=1 精确式：c_d(β)=a_d sin2βcos2β + b_d sin²2β；E_{β,γ}Var_γ[C]=Σ_d(|a_d|²/8+3|b_d|²/8)。
 B. 全参数 BP 扫描：2p 个参数的梯度方差（对随机角度的方差），min/均值 vs p,N。
 C. 近似比：3-正则 QAOA p=1..4 的最优 MaxCut 近似比（多起点优化 vs 暴力最优割）。
 D. 桥：末层状态在 C-本征基的相干 K_d 与末层系数 c_d 的关系（K_d 是否随 p 衰减）。

判据组：
 P1 伴随梯度 vs 中心差分一致（N=4,p=2，相对差<1e-6）
 P2 p=1 的 E_β 公式与 MC 一致（相对差<2e-2，采样误差内）
 P3 支撑 ⊆ {0,±2,...,±4Δ}
 P4 3-正则上 min_param Var 在 p≤4 不随 N 指数衰减（用 N=6→12 比值检验）
"""
import numpy as np, json, sys, os, itertools
from scipy.optimize import minimize
import networkx as nx

SQ = np.sqrt

def spins(N):
    j = np.arange(2**N)
    return 1 - 2*((j[:,None] >> np.arange(N)) & 1)

def cost_vec(N, edges):
    s = spins(N)
    C = np.zeros(2**N)
    for a,b in edges:
        C += s[:,a]*s[:,b]
    return C

def phase(psi, g, C):
    return psi*np.exp(-1j*g*C)

def mixer(psi, b, N, adjoint=False):
    c, s = np.cos(b), np.sin(b)
    out = psi.copy()
    if adjoint: s = -s
    for i in range(N):
        idx0 = np.where(((np.arange(2**N) >> i) & 1) == 0)[0]
        idx1 = idx0 | (1 << i)
        a = out[idx0].copy(); bb = out[idx1].copy()
        out[idx0] = c*a - 1j*s*bb
        out[idx1] = -1j*s*a + c*bb
    return out

def Xsum(psi, N):
    out = np.zeros_like(psi)
    for i in range(N):
        idx0 = np.where(((np.arange(2**N) >> i) & 1) == 0)[0]
        idx1 = idx0 | (1 << i)
        out[idx0] += psi[idx1]
        out[idx1] += psi[idx0]
    return out

def state(psi0, betas, gammas, N, C):
    psi = psi0.copy()
    for b, g in zip(betas, gammas):
        psi = phase(psi, g, C)
        psi = mixer(psi, b, N)
    return psi

def grads_adjoint(psi0, betas, gammas, N, C):
    p = len(betas)
    phis = [psi0.copy()]
    psi = psi0.copy()
    for b, g in zip(betas, gammas):
        psi = mixer(phase(psi, g, C), b, N)
        phis.append(psi.copy())
    lam = C*phis[-1]
    gg = np.zeros(p); gb = np.zeros(p)
    for l in range(p-1, -1, -1):
        # d/dgamma_l U_l = -i M_l C P_l ; w = M_l C (P_l phi_{l-1})
        wg = mixer(C*phase(phis[l], gammas[l], C), betas[l], N)
        gg[l] = 2*np.imag(np.vdot(lam, wg))
        # d/dbeta_l U_l = -i B U_l ; w = B phi_l
        gb[l] = 2*np.imag(np.vdot(lam, Xsum(phis[l+1], N)))
        # lambda_{l-1} = U_l^dagger lambda_l = e^{+i gamma C} M_l^dagger lambda_l
        lam = phase(mixer(lam, betas[l], N, adjoint=True), -gammas[l], C)
    return np.concatenate([gg, gb])

def grads_fd(psi0, betas, gammas, N, C, h=1e-6):
    p = len(betas)
    def E(bs, gs):
        s = state(psi0, bs, gs, N, C)
        return np.real(np.vdot(s, C*s))
    out = np.zeros(2*p)
    for l in range(p):
        for sign, arr, idx in [(1, betas, l), (-1, betas, l)]:
            pass
        bp = betas.copy(); bp[l] += h; bm = betas.copy(); bm[l] -= h
        out[l] = (E(bp, gammas) - E(bm, gammas))/(2*h)
        gp = gammas.copy(); gp[l] += h; gm = gammas.copy(); gm[l] -= h
        out[p+l] = (E(betas, gp) - E(betas, gm))/(2*h)
    # order: gamma first? return [gamma..., beta...]
    return np.concatenate([out[p:], out[:p]])

def fft_spectrum(N, C, betas, gammas, l, grid=128):
    psi0 = np.ones(2**N, complex)/SQ(2**N)
    g = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = np.array([np.real(np.vdot(state(psi0, betas, [gv if k==l else gammas[k] for k in range(len(gammas))], N, C),
                                    C*state(psi0, betas, [gv if k==l else gammas[k] for k in range(len(gammas))], N, C))) for gv in g])
    c = np.fft.fft(vals)/grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    return c, d

def spectrum_only(N, C, psi0, betas, gammas, l, grid=128):
    g = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = []
    for gv in g:
        gs = list(gammas); gs[l] = gv
        s = state(psi0, betas, gs, N, C)
        vals.append(np.real(np.vdot(s, C*s)))
    vals = np.array(vals)
    c = np.fft.fft(vals)/grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    p2 = np.abs(c)**2
    mask = (d != 0) & (p2 > 1e-12*max(p2.max(), 1e-300))
    return c, d, float(np.sum(p2[mask])), sorted(set(np.abs(d[mask]).tolist()))

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    out = {}

    # ---------- P1: adjoint vs FD ----------
    N, p = 4, 2
    G = nx.random_regular_graph(3, N, seed=1); edges = sorted(G.edges()); C = cost_vec(N, edges)
    psi0 = np.ones(2**N, complex)/SQ(2**N)
    betas = rng.uniform(0, 2*np.pi, p); gammas = rng.uniform(0, 2*np.pi, p)
    ga = grads_adjoint(psi0, betas, gammas, N, C)
    gf = grads_fd(psi0, betas, gammas, N, C)
    err = float(np.max(np.abs(ga-gf))/max(np.max(np.abs(gf)), 1e-12))
    print(f"P1 adjoint-vs-FD max rel err = {err:.2e}")
    out['P1_adjoint_fd_relerr'] = err

    # ---------- P2: p=1 exact ----------
    N = 8
    G = nx.random_regular_graph(3, N, seed=2); edges = sorted(G.edges()); C = cost_vec(N, edges)
    psi0 = np.ones(2**N, complex)/SQ(2**N)
    betas = np.array([0.4]); 
    # fit c_d(beta) = a sin2b cos2b + b sin^2 2b on a beta grid
    bgrid = np.linspace(0, np.pi/2, 9)
    coeffs = {}
    for bv in bgrid:
        betas1 = np.array([bv])
        c, d, varC, supp = spectrum_only(N, C, psi0, betas1, np.array([0.0]), 0, grid=64)
        for dd in np.unique(np.abs(d)):
            pass
    # instead: for each beta, get c_d for d>0; least squares over beta
    ds = None
    data = {}
    for bv in bgrid:
        c, d, varC, supp = spectrum_only(N, C, psi0, np.array([bv]), np.array([0.3]), 0, grid=64)
        if ds is None:
            ds = sorted(set([x for x in d if x>0]))
        for dd in ds:
            data.setdefault(dd, []).append(c[np.where(d==dd)[0][0]])
    A = np.array([[np.sin(2*bv)*np.cos(2*bv), np.sin(2*bv)**2] for bv in bgrid])
    Ebeta = 0.0; fit = {}
    for dd in ds:
        y = np.array(data[dd])
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        fit[str(dd)] = coef.tolist()
        Ebeta += 2*(np.abs(coef[0])**2/8 + 3*np.abs(coef[1])**2/8)
    # MC check
    M = 200; vs = []
    for _ in range(M):
        bv = rng.uniform(0, 2*np.pi)
        c, d, varC, supp = spectrum_only(N, C, psi0, np.array([bv]), np.array([0.3]), 0, grid=64)
        vs.append(varC)
    print(f"P2 E_beta Var_gamma: formula={Ebeta:.4g}  MC={np.mean(vs):.4g}±{np.std(vs)/np.sqrt(M):.2g}")
    out['P2'] = dict(formula=Ebeta, mc=np.mean(vs), mc_err=np.std(vs)/np.sqrt(M))

    # ---------- B: full-parameter BP scan ----------
    rows = []
    for kind in ['cycle','ladder','regular']:
        for n in [3,4,5]:
            N = n if kind=='cycle' else (2*n if kind=='ladder' else 0)
        pass
    configs = []
    for N in [6,8,10]:
        configs.append(('cycle', N, nx.cycle_graph(N)))
    for n in [3,4,5]:
        configs.append(('ladder', 2*n, nx.ladder_graph(n)))
    for N in [6,8,10,12]:
        for sd in [1,2]:
            configs.append(('regular', N, nx.random_regular_graph(3, N, seed=sd)))
    for kind, N, G in configs:
        edges = sorted(G.edges()); C = cost_vec(N, edges)
        psi0 = np.ones(2**N, complex)/SQ(2**N)
        for p in range(1, 7):
            if N >= 12 and p > 3: continue
            M = 80
            V = np.zeros(2*p)
            for _ in range(M):
                betas = rng.uniform(0, 2*np.pi, p); gammas = rng.uniform(0, 2*np.pi, p)
                g = grads_adjoint(psi0, betas, gammas, N, C)
                V += g*g
            V /= M
            rows.append(dict(kind=kind, N=N, p=p, min=float(V.min()), mean=float(V.mean()),
                             per=float(V.mean()/p)))
        print(f"{kind:7s} N={N:2d} done")
    out['BP'] = rows

    # ---------- C: approximation ratio ----------
    def ratio_row(N, G, p):
        edges = sorted(G.edges()); C = cost_vec(N, edges); m = len(edges)
        # brute force optimal cut
        best = -1
        for mask in range(1 << N):
            s = 1 - 2*((mask >> np.arange(N)) & 1)
            cut = sum(1 for a,b in edges if s[a]*s[b] < 0)
            best = max(best, cut)
        psi0 = np.ones(2**N, complex)/SQ(2**N)
        def E(x):
            betas = x[:p]; gammas = x[p:]
            s = state(psi0, betas, gammas, N, C)
            return np.real(np.vdot(s, C*s))
        bestE = 1e9
        for trial in range(8):
            x0 = rng.uniform(0, 2*np.pi, 2*p)
            res = minimize(E, x0, method='BFGS', options=dict(maxiter=300))
            bestE = min(bestE, res.fun)
        cut = (m - bestE)/2
        return cut/best, bestE, best
    ratio_rows = []
    for N in [6, 8, 10, 12]:
        G = nx.random_regular_graph(3, N, seed=5)
        for p in [1,2,3]:
            if N >= 12 and p > 2: continue
            r, be, bc = ratio_row(N, G, p)
            ratio_rows.append(dict(N=N, p=p, ratio=float(r), bestE=float(be), optcut=int(bc)))
            print(f"ratio N={N:2d} p={p}: {r:.4f} (opt cut {bc})")
    out['ratio'] = ratio_rows

    # ---------- D: bridge K_d vs c_d (last gamma) ----------
    bridge = []
    for N in [6, 8, 10]:
        for sd in [1,2]:
            G = nx.random_regular_graph(3, N, seed=sd); edges = sorted(G.edges()); C = cost_vec(N, edges)
            psi0 = np.ones(2**N, complex)/SQ(2**N)
            for p in [1,2,3,4]:
                betas = rng.uniform(0, 2*np.pi, p); gammas = rng.uniform(0, 2*np.pi, p)
                c, d, varC, supp = spectrum_only(N, C, psi0, betas, gammas, p-1, grid=64)
                # state before last gamma
                psi = psi0.copy()
                for k in range(p-1):
                    psi = mixer(phase(psi, gammas[k], C), betas[k], N)
                # coherence K_d for single flips: sum over j of conj(psi_j) psi_{j xor flip_i} grouped by dC
                K = {}
                for i in range(N):
                    idx = np.arange(2**N)
                    fidx = idx ^ (1 << i)
                    dC = C[fidx] - C
                    val = np.conj(psi)*psi[fidx]
                    for dd in np.unique(np.abs(dC)):
                        if dd == 0: continue
                        K[dd] = K.get(dd, 0) + np.sum(val[np.abs(dC)==dd])
                cdict = {int(x): c[np.where(d==x)[0][0]] for x in np.unique(d) if x != 0}
                bridge.append(dict(N=N, sd=sd, p=p, varC=varC,
                                   K={str(k): float(np.abs(v)) for k,v in K.items()},
                                   c={str(k): float(np.abs(v)) for k,v in cdict.items() if abs(v)>1e-12}))
    out['bridge'] = bridge
    json.dump(out, open('ZeroGPU/results/qaoa_sweetspot_scan.json','w'), indent=1)
    print('saved')
