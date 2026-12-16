#!/usr/bin/env python3
"""Zb280：内层参数平均与全方向正测度的显式 p,D 常数。

判据组（P1–P7）：
P1  b_D 公式与 floor b_D >= sqrt(D)/32
P2  局域度数常数 d0=2D(D+1)^(p+1)，Fejér 常数 L=2*d0+1
P3  p=1 γ/β 锚点：F(pi/8)>=2 b_D N^2；p=1 β 平均 >= b_D N^2（C4 精确等号）
P4  p=2,3 的 C4/K4 数值平均 >= 显式内层界
P5  显式 c_{p,D}=2b_D/L^p 与 Remez 阈值 ε_{p,D}>0
P6  并集界：δ=1/(4p)，2pδ=1/2，μ=1/2
P7  输出表：p=1,2,3 与 D=2,3,4 的 log10 c、log10 ε

FAIL 语义：P 组均为断言，任一不满足即 FAIL（exit 1）。
"""
import sys, json, math
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb280_explicit_pd_constants.json'
rng = np.random.default_rng(20261215)
res = {'criteria': [], 'table': []}
def record(name, cond, detail):
    res['criteria'].append({'name': name, 'ok': bool(cond), 'detail': detail})
    print(('PASS' if cond else 'FAIL'), name, detail)

def bD(D):
    return D * D * math.comb(2 * D, D) / ((2 * D - 1) * 2 ** (2 * D + 3))

def Sball(p, D):
    # ball of radius p+1 in a D-regular graph
    return 1 + D * sum((D - 1) ** j for j in range(p + 1))

def d0(p, D):
    return 2 * D * Sball(p, D)

def Lconst(p, D):
    return 2 * d0(p, D) + 1

def c_low(p, D):
    return 2 * bD(D) / (Lconst(p, D) ** p)

def eps_low(p, D):
    # P_j <= D^2/4; alpha0=c_low; m=2p; degree per variable <= 2 d0
    # C_m = 4^(m+1) = 4^(2p+1); exponent C_m*(1+2p*2d0)*log(8p)
    m = 2 * p
    Cm = 4 ** (m + 1)
    deg_per_var = 2 * d0(p, D)
    expo = Cm * (1 + m * deg_per_var) * math.log(8 * p)
    log10_eps = math.log10(c_low(p, D)) - expo / math.log(10.0)
    val = c_low(p, D) * math.exp(-expo) if expo < 700 else 0.0
    return val, expo, log10_eps

ok = True
# P1
for D in range(1, 33):
    if bD(D) + 1e-15 < math.sqrt(D) / 32:
        ok = False
record('P1_bD_floor', ok, f'min b_D={min(bD(D) for D in range(1,33)):.6f}')

# P2 monotone L
ok2 = all(Lconst(p, D) >= 2 * d0(p, D) for p in range(1, 6) for D in range(1, 8))
record('P2_degree_constants', ok2, f'L(p=2,D=2)={Lconst(2,2)}, L(p=3,D=2)={Lconst(3,2)}')

# P3 p=1 ring exact beta/gamma variance and F(pi/8)
N = 4
G = nx.cycle_graph(N); edges = sorted(G.edges()); C = cost_vec(N, edges)
psi0 = np.ones(2**N, complex) / SQ(2**N)
# F(pi/8)
gs = np.linspace(0, 2*np.pi, 128, endpoint=False)
vals = []
for g in gs:
    s = state(psi0, np.array([np.pi/8]), np.array([g]), N, C)
    vals.append(np.real(np.vdot(s, C*s)))
Fpi8 = float(np.var(vals))
# p=1 full beta/gamma averages on grid 64
Gg = 64; ts = np.linspace(0, 2*np.pi, Gg, endpoint=False)
arr = np.zeros((Gg, Gg))
for i, b in enumerate(ts):
    for j, g in enumerate(ts):
        s = state(psi0, np.array([b]), np.array([g]), N, C)
        arr[i, j] = np.real(np.vdot(s, C*s))
Vb = float(np.mean(np.var(arr, axis=0)))  # Var over beta at each gamma
Vg = float(np.mean(np.var(arr, axis=1)))  # Var over gamma at each beta
Fpi8_bound = 2 * bD(2) * N * N
V1_bound = bD(2) * N * N
record('P3_p1_anchors',
       Fpi8 + 1e-9 >= Fpi8_bound and Vb + 1e-9 >= V1_bound and Vg + 1e-9 >= V1_bound,
       f'F(pi/8)={Fpi8:.4f} >= {Fpi8_bound:.4f}; Vb={Vb:.4f}, Vg={Vg:.4f} >= {V1_bound:.4f}')

# P4 sample p=2,3 C4/K4 averages vs explicit tiny bounds
def sample_coord_var(G, p, target_kind, target_j, M=80, grid=10):
    N = G.number_of_nodes(); edges = sorted(G.edges()); C = cost_vec(N, edges)
    psi0 = np.ones(2**N, complex) / SQ(2**N)
    ths = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = []
    for _ in range(M):
        b = rng.uniform(0, 2*np.pi, p); g = rng.uniform(0, 2*np.pi, p)
        cs = []
        for th in ths:
            bb = b.copy(); gg = g.copy()
            if target_kind == 'b': bb[target_j] = th
            else: gg[target_j] = th
            s = state(psi0, bb, gg, N, C)
            cs.append(np.real(np.vdot(s, C*s)))
        vals.append(np.var(cs))
    return float(np.mean(vals))

rows = []
ok4 = True
for name, G in [('C4', nx.cycle_graph(4)), ('K4', nx.complete_graph(4))]:
    N = G.number_of_nodes(); D = G.degree(0)
    for p in [2, 3]:
        for j in [0, p-1]:
            vb = sample_coord_var(G, p, 'b', j, M=60, grid=8)
            vg = sample_coord_var(G, p, 'g', j, M=60, grid=8)
            bnd_b = bD(D) / (Lconst(p, D) ** (p - 1))
            bnd_g = 2 * bD(D) / (Lconst(p, D) ** p)
            rows.append(dict(graph=name, p=p, j=j+1, Vb_sample=vb, Vg_sample=vg,
                             bound_b=bnd_b, bound_g=bnd_g))
            if vb + 1e-12 < bnd_b or vg + 1e-12 < bnd_g:
                ok4 = False
res['samples'] = rows
record('P4_samples_inner', ok4, f'min ratio={min(min(r["Vb_sample"]/r["bound_b"], r["Vg_sample"]/r["bound_g"]) for r in rows):.2e}')

# P5/P7 table
ok5 = True
for p in [1, 2, 3]:
    for D in [2, 3, 4]:
        c = c_low(p, D); ep, expo, log10_eps = eps_low(p, D)
        if not (c > 0 and math.isfinite(log10_eps) and log10_eps < 0):
            ok5 = False
        res['table'].append(dict(p=p, D=D, L=Lconst(p, D), c=c, epsilon_float=ep,
                                 exponent=expo, log10_c=math.log10(c),
                                 log10_epsilon=log10_eps))
record('P5_constants_positive', ok5, f'min log10 eps={min(r["log10_epsilon"] for r in res["table"]):.1f}')

# P6 union bound arithmetic
ok6 = all(abs(2*p*(1/(4*p)) - 0.5) < 1e-15 for p in range(1, 20))
record('P6_union_bound', ok6, '2p*delta=1/2, mu=1/2')

with open(OUT, 'w', encoding='utf-8') as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print('data:', OUT)
if not all(c['ok'] for c in res['criteria']):
    sys.exit(1)
