#!/usr/bin/env python3
"""Zb279：末层相位方差的一致度数下界（D 随 N 增长与 p(N) 窗口）。

判据组（P1–P9）：
P1  组合恒等式 sum_k (2k-D)^2 C(D,k)^2 / 4^D == 8 b_D
P2  b_D >= sqrt(D)/32（D=1..64）；从而任意 D-regular 图 2 b_D >= 1/16
P3  p=1, beta=pi/8：F(beta) >= 2 b_D N^2（环图与随机 D-正则图）
P4  p=1：E_beta F(beta) >= (2/5) b_D N^2
P5  p=1：F(beta) 作为 beta 函数频率只含 0,±4,±8（deg_{2beta}<=4）
P6  p=2,3：末层 gamma_p 方差样本均值 >= 2 b_D N^2 / 5^p
P7  p=1：梯度方差 >= 代价方差（FFT 谱）
P8  数值表：D=2,4,6,8,10 新界 2 b_D N^2/5^p 与旧界 N^2 D^2 2^{-2D-2}/5^{p-1}
P9  p 窗口：N=10^6,10^12,10^18 下新界正指数 p_max 与旧界（D=N-1）对比

FAIL 语义：P 组均为断言，任一不满足即 FAIL（exit 1）。
"""
import sys, json, math
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb279_uniform_degree_last_layer.json'
rng = np.random.default_rng(20261215)
res = {'criteria': [], 'rows': {}}


def record(name, cond, detail):
    res['criteria'].append({'name': name, 'ok': bool(cond), 'detail': detail})
    print(('PASS' if cond else 'FAIL'), name, detail)


def bD(D):
    return D * D * math.comb(2 * D, D) / ((2 * D - 1) * 2 ** (2 * D + 3))


# ---------- P1: exact combinatorial identity ----------
maxdiff = 0.0
for D in range(1, 21):
    S = sum((2 * k - D) ** 2 * math.comb(D, k) ** 2 for k in range(D + 1)) / (4.0 ** D)
    maxdiff = max(maxdiff, abs(S - 8.0 * bD(D)))
record('P1_identity', maxdiff < 1e-12, f'max|S-8b_D|={maxdiff:.3e}')

# ---------- P2: lower bound b_D >= sqrt(D)/32 ----------
minratio = min(bD(D) / math.sqrt(D) for D in range(1, 65))
minb = min(bD(D) for D in range(1, 65))
record('P2_bD_floor', minratio >= 1.0 / 32.0, f'min b_D/sqrt(D)={minratio:.6f} >= {1/32:.6f}; min b_D={minb:.6f}')
res['bD_table'] = {str(D): bD(D) for D in [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20]}


# ---------- graph families ----------
def cycle_graph(N):
    G = nx.cycle_graph(N)
    return G

def random_regular(N, D, seed):
    return nx.random_regular_graph(D, N, seed=seed)

def edges_of(G):
    return sorted(G.edges())


def F_beta_grid(N, edges, G_angle=32, gamma_grid=32):
    """Return F(beta)=Var_gamma C(beta,gamma) on beta grid, and beta values."""
    C = cost_vec(N, edges)
    psi0 = np.ones(2 ** N, complex) / SQ(2 ** N)
    betas = np.linspace(0, 2 * np.pi, G_angle, endpoint=False)
    gammas = np.linspace(0, 2 * np.pi, gamma_grid, endpoint=False)
    vals = np.zeros((G_angle, gamma_grid))
    for ib, b in enumerate(betas):
        for ig, g in enumerate(gammas):
            s = state(psi0, np.array([b]), np.array([g]), N, C)
            vals[ib, ig] = np.real(np.vdot(s, C * s))
    F = np.var(vals, axis=1)  # Var over gamma at each beta
    return betas, F, C


# ---------- P3/P4/P5: p=1 ring and random regular ----------
rows = []
ok3 = ok4 = ok5 = True
for name, G in [('cycle6', cycle_graph(6)), ('cycle8', cycle_graph(8)),
                ('reg3_N6', random_regular(6, 3, 1)), ('reg3_N8', random_regular(8, 3, 2)),
                ('reg4_N8', random_regular(8, 4, 3))]:
    N = G.number_of_nodes(); D = G.degree(0)
    edges = edges_of(G)
    betas, F, C = F_beta_grid(N, edges, G_angle=32, gamma_grid=32)
    # beta=pi/8 is index 2 in 32 grid
    i_b = 2
    # refine by direct compute at pi/8
    psi0 = np.ones(2 ** N, complex) / SQ(2 ** N)
    gs = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    cs = []
    for g in gs:
        s = state(psi0, np.array([np.pi / 8]), np.array([g]), N, C)
        cs.append(np.real(np.vdot(s, C * s)))
    F_pi8 = float(np.var(cs))
    bound_pi8 = 2.0 * bD(D) * N * N
    V1 = float(np.mean(F))
    bound_V1 = (2.0 / 5.0) * bD(D) * N * N
    if not (F_pi8 + 1e-9 >= bound_pi8): ok3 = False
    if not (V1 + 1e-9 >= bound_V1): ok4 = False
    # frequency check: FFT of F in beta; allowed k=0, +-2, +-4 (freq 4,8)
    amp = np.abs(np.fft.fft(F) / len(F))
    ks = [int(k) for k in range(len(F)) if amp[k] > 1e-6]
    # map to signed frequency; for 32 points, allowed 0,2,-2,4,-4? wait k=4 -> freq4, k=2 ->2? check
    allowed = {0, 4, 28, 8, 24}
    if not set(ks).issubset(allowed):
        ok5 = False
    rows.append(dict(graph=name, N=N, D=D, F_pi8=F_pi8, bound_pi8=bound_pi8,
                     V1=V1, bound_V1=bound_V1, freq_ks=ks))
res['rows']['p1'] = rows
record('P3_F_beta_pi8', ok3, 'all tested graphs F(pi/8)>=2 b_D N^2')
record('P4_V1', ok4, 'all tested graphs E_beta F >= (2/5) b_D N^2')
record('P5_degree', ok5, f'frequency supports={[r["freq_ks"] for r in rows]}')


# ---------- P6: p=2,3 last-layer variance sampling ----------
def sample_V_last(N, edges, p, kind='gamma', M=200, grid=16):
    """Sample E_{other angles} Var_{target}[C] for last-layer parameter."""
    C = cost_vec(N, edges)
    psi0 = np.ones(2 ** N, complex) / SQ(2 ** N)
    vals = []
    ths = np.linspace(0, 2 * np.pi, grid, endpoint=False)
    for _ in range(M):
        bs = rng.uniform(0, 2 * np.pi, p)
        gs = rng.uniform(0, 2 * np.pi, p)
        cs = []
        for th in ths:
            b = bs.copy(); g = gs.copy()
            if kind == 'gamma':
                g[-1] = th
            else:
                b[-1] = th
            s = state(psi0, b, g, N, C)
            cs.append(np.real(np.vdot(s, C * s)))
        vals.append(np.var(cs))
    return float(np.mean(vals))

ok6 = True
p_rows = []
for name, G, p in [('cycle6', cycle_graph(6), 2), ('cycle6', cycle_graph(6), 3),
                   ('reg3_N6', random_regular(6, 3, 4), 2),
                   ('reg3_N6', random_regular(6, 3, 4), 3)]:
    N = G.number_of_nodes(); D = G.degree(0); edges = edges_of(G)
    V = sample_V_last(N, edges, p, 'gamma', M=120, grid=16)
    bound = 2.0 * bD(D) * N * N / (5 ** p)
    p_rows.append(dict(graph=name, N=N, D=D, p=p, V_sample=V, bound=bound))
    if not (V + 1e-9 >= bound):
        ok6 = False
res['rows']['last_layer'] = p_rows
record('P6_p23_last_layer', ok6, f'min ratio={min(r["V_sample"]/r["bound"] for r in p_rows):.2f}')

# ---------- P7: gradient >= variance for p=1 ----------
ok7 = True
for name, G in [('cycle6', cycle_graph(6)), ('reg3_N6', random_regular(6, 3, 1))]:
    N = G.number_of_nodes(); edges = edges_of(G); C = cost_vec(N, edges)
    psi0 = np.ones(2 ** N, complex) / SQ(2 ** N)
    for b in rng.uniform(0, 2 * np.pi, 4):
        gs = np.linspace(0, 2 * np.pi, 32, endpoint=False)
        cs = []
        for g in gs:
            s = state(psi0, np.array([b]), np.array([g]), N, C)
            cs.append(np.real(np.vdot(s, C * s)))
        cs = np.array(cs)
        cfft = np.fft.fft(cs) / len(cs)
        d = np.fft.fftfreq(len(cs), d=1/len(cs))
        vc = float(np.sum(np.abs(cfft[d != 0]) ** 2))
        vd = float(np.sum((d ** 2) * np.abs(cfft) ** 2))
        if not (vd + 1e-9 >= vc):
            ok7 = False
record('P7_grad_ge_var', ok7, 'p=1 random samples: Var(gradient)>=Var(C)')

# ---------- P8: new vs old bound table ----------
table = []
for D in [2, 4, 6, 8, 10]:
    new = 2.0 * bD(D)
    old = D * D * 2 ** (-2 * D - 2)
    table.append(dict(D=D, new_coeff=2.0 * bD(D), old_coeff=D * D * 2 ** (-2 * D - 2),
                      ratio_new_over_old=(2.0 * bD(D)) / (D * D * 2 ** (-2 * D - 2))))
res['rows']['bound_compare'] = table
record('P8_bound_compare', table[-1]['new_coeff'] > table[-1]['old_coeff'],
       f'new/old at D=10 = {table[-1]["ratio_new_over_old"]:.2f}; table saved')

# ---------- P9: p window table ----------
window = []
for N in [10 ** 6, 10 ** 12, 10 ** 18]:
    # new bound: N^2/(16 * 5^p) >= N^eps? use positive exponent criterion 2 - p ln5/lnN >0
    pnew = int(math.floor(2 * math.log(N) / math.log(5)))
    # old bound with D=N-1: exponent 2 - (2D+...)*ln2/lnN - p ln5/lnN <0 already; for D=2 old:
    pold_d2 = int(math.floor((2 * math.log(N) + math.log(64)) / math.log(5)))
    window.append(dict(N=N, p_max_new_any_D=pnew, p_max_old_D2=pold_d2))
res['rows']['window'] = window
record('P9_window', all(w['p_max_new_any_D'] >= 10 for w in window),
       f'window table saved; p_max_new(1e18)={window[-1]["p_max_new_any_D"]}')

with open(OUT, 'w', encoding='utf-8') as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print('data:', OUT)
if not all(c['ok'] for c in res['criteria']):
    sys.exit(1)
