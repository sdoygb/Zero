#!/usr/bin/env python3
"""Zb253：真双拷贝通道 T 的固定点公式与条件值。

在 H_+ (dim a=2^{N-1}) 上，T 作用在 H_+⊗H_+ 的算子空间（a^4 维）：
D_C 保留 c1+c2=c3+c4，D_B 在 B 本征基保留 b1+b2=b3+b4（b 取整到 1e-8 防
浮点近零分裂）。若固定空间为 span{I,F}（F 为交换算子），则固定点为
X_*=(I+F)/(a(a+1))，且
V_inf = [Tr C^2 - E_beta sum_lambda ||P_lambda e^{i beta B} C e^{-i beta B} P_lambda||_F^2]
        / [a(a+1)].
脚本：
(1) 对 N=6 的不对称图（条件 C 成立）实际迭代 T 验证 X_{k}→X_*，并核对公式；
(2) 对 G*=random_regular_graph(3,12,seed=3) 用网格 13/25 计算公式值。
"""
import sys, json, time
import numpy as np
import networkx as nx
import scipy.sparse as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb253_true_T_fixed_point_formula.json'


def build_arrays(N, G):
    d = 1 << N; a = d // 2; mask = d - 1
    Cv = np.array([int(round(float(x))) for x in cost_vec(N, sorted(G.edges()))], dtype=int)[:a].astype(float)
    rows = []; cols = []
    for x in range(a):
        for i in range(N):
            z = x ^ (1 << i); y = min(z, z ^ mask)
            rows.append(y); cols.append(x)
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(a, a)).toarray()
    b, U = np.linalg.eigh(B)
    b = np.round(b, 8)
    return Cv, B, b, U, a


def formula_value(Cv, b, U, grid):
    a = len(Cv)
    Cdiag = np.diag(Cv)
    C_B = U.conj().T @ Cdiag @ U
    maskC = (Cv[:, None] == Cv[None, :])
    TrC = float(np.sum(Cv)); TrC2 = float(np.sum(Cv ** 2))
    betas = np.linspace(0.0, 2.0 * np.pi, grid, endpoint=False)
    terms = []
    for beta in betas:
        Dp = np.exp(1j * beta * b); Dm = np.exp(-1j * beta * b)
        Cb = U @ (Dp[:, None] * C_B * Dm[None, :]) @ U.conj().T
        s = float(np.sum((np.abs(Cb) ** 2) * maskC))
        terms.append(s)
    avg = float(np.mean(terms))
    Vinf = (TrC2 - avg) / (a * (a + 1))
    return TrC, TrC2, avg, Vinf


def main():
    out = {'criteria': []}
    ok = True
    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # ---- N=6 asymmetric graph (condition C holds) ----
    rng = np.random.default_rng(1)
    G6 = None
    for _ in range(1000):
        H = nx.gnp_random_graph(6, 0.45, seed=int(rng.integers(1e9)))
        if nx.is_connected(H):
            cnt = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(H, H).isomorphisms_iter())
            if cnt == 1 and H.number_of_edges() >= 6:
                G6 = H; break
    out['G6_edges'] = sorted([list(e) for e in G6.edges()])
    Cv6, B6, b6, U6, a6 = build_arrays(6, G6)
    M6 = a6 * a6
    V6 = np.kron(U6, U6)
    row_i1 = np.repeat(np.arange(a6), a6)
    row_i2 = np.tile(np.arange(a6), a6)
    Csum6 = np.add.outer(Cv6, Cv6).ravel()
    maskC6 = (Csum6[:, None] == Csum6[None, :])
    Bsum6 = np.add.outer(b6, b6).ravel()
    maskB6 = (Bsum6[:, None] == Bsum6[None, :])
    ECmask6 = ((Cv6[row_i1][:, None] == Cv6[row_i1][None, :]) &
               (Cv6[row_i2][:, None] == Cv6[row_i2][None, :]))
    F6 = np.zeros((M6, M6))
    for i in range(a6):
        for j in range(a6):
            F6[i * a6 + j, j * a6 + i] = 1.0
    Xstar6 = (np.eye(M6) + F6) / (a6 * (a6 + 1))
    X = np.ones((M6, M6), complex) / (a6 * a6)
    dists = []
    t0 = time.time()
    for k in range(40):
        XC = maskC6 * X
        XB = V6.conj().T @ XC @ V6
        XB = maskB6 * XB
        X = V6 @ XB @ V6.conj().T
        if (k + 1) % 10 == 0:
            dists.append(float(np.linalg.norm(X - Xstar6) / np.linalg.norm(Xstar6)))
    # T(Xstar) residual (direct fixed-point check)
    XC = maskC6 * Xstar6
    XB = V6.conj().T @ XC @ V6
    XB = maskB6 * XB
    TXstar = V6 @ XB @ V6.conj().T
    res = float(np.linalg.norm(TXstar - Xstar6) / np.linalg.norm(Xstar6))
    rec('P1_Xstar_fixed', res < 1e-10,
        f'residual={res:.2e}; dists_10_20_30_40={dists}, t={time.time()-t0:.1f}s')
    # direct V_inf from Xstar and T_ind
    Y = ECmask6 * Xstar6
    YB = V6.conj().T @ Y @ V6
    YB = maskB6 * YB
    YT = V6 @ YB @ V6.conj().T
    Cvals6 = Cv6[row_i1] * Cv6[row_i2]
    Vinf_direct = float(np.sum(Cvals6 * np.diag(Xstar6 - YT)).real)
    TrC6, TrC2_6, avg6, Vinf_formula6 = formula_value(Cv6, b6, U6, 33)
    rec('P2_asym6_formula_match', abs(Vinf_direct - Vinf_formula6) < 1e-9,
        f'direct={Vinf_direct:.10f}, formula={Vinf_formula6:.10f}')

    # ---- G* N=12 seed3 ----
    G12 = nx.random_regular_graph(3, 12, seed=3)
    out['G12_edges'] = sorted([list(e) for e in G12.edges()])
    Cv12, B12, b12, U12, a12 = build_arrays(12, G12)
    t0 = time.time()
    res13 = formula_value(Cv12, b12, U12, 13)
    t13 = time.time() - t0
    t0 = time.time()
    res25 = formula_value(Cv12, b12, U12, 25)
    t25 = time.time() - t0
    print('G* grid13', res13, 't', round(t13, 1), 'grid25', res25, 't', round(t25, 1))
    rec('P3_grid_agree', abs(res13[3] - res25[3]) < 1e-12,
        f'Vinf13={res13[3]:.10f}, Vinf25={res25[3]:.10f}')
    bound = 36 / 4098
    rec('P4_below_bound', res25[3] < bound, f'Vinf={res25[3]:.8f} < 6/683={bound:.8f}')
    # compare with Zb251 MC p=100
    mc_mean, mc_se = 0.00358, 0.00099
    rec('P5_mc_compatible', abs(res25[3] - mc_mean) <= 3 * mc_se,
        f'Vinf={res25[3]:.5f}, MC p100={mc_mean:.5f}±{mc_se:.5f}')

    out['asym6'] = dict(TrC=TrC6, TrC2=TrC2_6, avg=avg6,
                        Vinf_direct=Vinf_direct, Vinf_formula=Vinf_formula6,
                        dists=dists)
    out['Gstar'] = dict(TrC=res25[0], TrC2=res25[1], avg=res25[2],
                        Vinf_grid13=res13[3], Vinf_grid25=res25[3],
                        bound=bound)
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)


if __name__ == '__main__':
    main()
