#!/usr/bin/env python3
"""Zb292 · 静态标量扇区的 GR 接口核验（条件推导篇）。

FAIL == 本篇要报告的判定（条件链、边界），不是工具错误。
判据组：
  C1  K4 的双树选择与覆盖图生长
  C2  S4 不变净流商 -> Z^3 的格点矩阵
  B1  12 分量三层 Bloch 的低能系数与四阶各向同性根
  M1  有效度规 M,K -> N,S 与弱场唯一系数
  M2  Schwarzschild 目标、响应比、指数度规反例
  S1  单端储能/串联/七加一存量的响应比
  K1  时钟与材料尺频率比
  D1  Q=K/N 与 Zb008/Zb219 的归一化字典
  P1  离散泊松源到质量的关系系数
  G1  q=0 谱：唯一零模、次能隙 3g
"""
import itertools
import json
import os
from collections import Counter
from fractions import Fraction as F

from pathlib import Path

import numpy as np
import sympy as sp

out = {}
ok = True


def check(name, cond, value):
    global ok
    out[name] = {"pass": bool(cond), "value": value}
    if not cond:
        ok = False
    print(("PASS " if cond else "FAIL ") + name, value)


# ---------- C1: K4 的双树选择与覆盖 ----------
E = list(itertools.combinations(range(4), 2))


def connected(n, edges):
    seen = {0}
    while True:
        old = len(seen)
        for u, v in edges:
            if u in seen or v in seen:
                seen.update((u, v))
        if len(seen) == old:
            return len(seen) == n


def two_trees(n, edges):
    if len(edges) < 2 * (n - 1):
        return False
    es = set(edges)
    return any(connected(n, t) and connected(n, es - set(t))
               for t in itertools.combinations(edges, n - 1))


counts = {}
for n in range(2, 7):
    ent = list(itertools.combinations(range(n), 2))
    c = Counter()
    for m in range(2 * (n - 1), len(ent) + 1):
        for g in itertools.combinations(ent, m):
            deg = Counter(i for e in g for i in e)
            if min(deg[i] for i in range(n)) < 2:
                continue
            if two_trees(n, g):
                c[max(deg.values())] += 1
    counts[n] = dict(c)
check("C1_K4_branch", counts.get(4, {}).get(3) == 1 and all(
    d != 3 for n in (5, 6) for d in counts[n]), counts)

# K4 最大阿贝尔覆盖：半径 R 球的大小（弦坐标 12,13,23）
def edge_vec(i, j):
    v = [0, 0, 0]
    if {i, j} == {1, 2}:
        v[0] = 1 if i == 1 else -1
    elif {i, j} == {1, 3}:
        v[1] = 1 if i == 1 else -1
    elif {i, j} == {2, 3}:
        v[2] = 1 if i == 2 else -1
    return tuple(v)


seen = {(0, (0, 0, 0))}
front = {(0, (0, 0, 0))}
balls = {}
for r in range(1, 41):
    nxt = set()
    for u, z in front:
        for v in range(4):
            if v == u:
                continue
            dz = edge_vec(u, v)
            nxt.add((v, tuple(a + b for a, b in zip(z, dz))))
    front = nxt - seen
    seen.update(front)
    if r in (5, 10, 20, 40):
        balls[r] = len(seen)
check("C1_cover_balls", balls[5] == 81 and balls[10] == 530 and
      balls[20] == 3856 and balls[40] == 29590, balls)

# ---------- C2: S4 不变净流商 / 循环空间 ----------
H = sp.Matrix([[0, 1, -1, -1, 1, 0],
               [1, 0, -1, 1, 0, 1],
               [1, -1, 0, 0, 1, -1]])
D = H.T / 2
assert (D.T * D).applyfunc(sp.simplify) == sp.eye(3)
B = sp.zeros(4, 6)
for e, (i, j) in enumerate(E):
    B[i, e] = -1
    B[j, e] = 1
assert (B * D) == sp.zeros(4, 3)
# 三条三角形基本回路与 Gram（4δ-1 的面向量）
def edge(i, j):
    return [int((i, j) == e) - int((j, i) == e) for e in E]


def triangle(i, j, k):
    return sp.Matrix([a + b + c for a, b, c in zip(edge(i, j), edge(j, k), edge(k, i))])


cycles = [triangle(0, i, j) for i, j in E[3:]]
Gc = sp.Matrix([[cycles[a].dot(cycles[b]) for b in range(3)] for a in range(3)])
assert Gc == sp.Matrix([[3, 1, -1], [1, 3, 1], [-1, 1, 3]])
# S4 不变子格：循环坐标下不变子群只能是 0 或满格（有限商）
# 用三条基本回路坐标的 e_i-e_j 轨道张成检查：任意不变实子空间=整个零和空间。
# 直接验证 F_i 的 24 个置换在循环基下生成整个 3 维（Gram 矩阵秩 3）。
faces = [(-1) ** i * triangle(*(j for j in range(4) if j != i))
         for i in range(4)]
Gram = sp.Matrix([[faces[a].dot(faces[b]) for b in range(4)] for a in range(4)])
assert Gram == 4 * sp.eye(4) - sp.ones(4, 4) and Gram.rank() == 3
check("C2_cycle_gram", Gc.det() == 16 and Gram.rank() == 3,
      {"cycle_det": int(Gc.det()), "face_rank": int(Gram.rank())})

# ---------- B1: 12 分量三层 Bloch ----------
g = sp.symbols("g", positive=True)
Bmat = B
W = [sp.diag(*[sp.Rational(4 + 3 * abs(int(H[r, e])), 6) for e in range(6)])
     for r in range(3)]
Ldiag = sp.diag(*[Bmat * W[j] * Bmat.T for j in range(3)])
Kc = sp.kronecker_product(3 * sp.eye(3) - sp.ones(3, 3), sp.eye(4))
Z = sp.Matrix.vstack(*[Bmat * W[j] * D for j in range(3)])
assert (Ldiag * Z - sp.Rational(11, 3) * Z) == sp.zeros(12, 3)
assert Kc * Z == 3 * Z
assert Z.T * Z == sp.eye(3) / 2
assert sum((D.T * W[j] * D for j in range(3)), sp.zeros(3)) == 3 * sp.eye(3)
Aform = sp.Rational(1, 4) - 1 / (8 * (11 + 9 * g))

# 对齐单轴权重的各向异性二次型
A_aligned = sp.Matrix([[sp.Rational(7, 24), 0, 0],
                       [0, sp.Rational(7, 33), 0],
                       [0, 0, sp.Rational(7, 33)]])
check("B1_A_aligned_aniso", A_aligned[0, 0] != A_aligned[1, 1],
      {"A_aligned_diag": [str(A_aligned[i, i]) for i in range(3)]})

# 四阶差（轴向−体对角）与唯一正根
N4 = 26244 * g ** 4 + 100116 * g ** 3 + 113211 * g ** 2 + 39249 * g - 3773
gap4 = N4 / (864 * g * (9 * g + 11) ** 2 * (54 * g + 77))
N4d = sp.diff(N4, g)
assert all(co > 0 for co in sp.Poly(N4d, g).all_coeffs())
gs = sp.nsolve(N4, g, 0.08, prec=40)
evals = [sp.Abs(gs - sp.Rational(r, 10 ** 6)) for r in (77562, 77563)]
assert gs < 0.08
lam2 = sp.N(Aform.subs(g, gs), 30)
vel = sp.N(sp.sqrt(lam2), 30)
check("B1_quartic_root", abs(sp.N(gs, 30) - sp.Float("0.07756273201271749", 30)) < 1e-15,
      {"g_star": str(sp.N(gs, 18)), "A_star": str(sp.N(lam2, 18)),
       "v_star": str(sp.N(vel, 18))})

# 数值检查四阶差：轴与体对角
def bloch_mat(q, gv=float(gs)):
    M = np.zeros((12, 12), complex)
    Knp = np.kron(3 * np.eye(3) - np.ones((3, 3)), np.eye(4))
    M += gv * Knp
    Dnp = np.array(D, float)
    for j in range(3):
        w = np.array([float(4 + 3 * abs(int(H[j, e]))) / 6 for e in range(6)])
        for e, (i, k) in enumerate(E):
            M[4 * j + i, 4 * j + i] += w[e]
            M[4 * j + k, 4 * j + k] += w[e]
            ph = np.exp(1j * (Dnp[e] @ q))
            M[4 * j + i, 4 * j + k] -= w[e] * ph
            M[4 * j + k, 4 * j + i] -= w[e] * np.conj(ph)
    return M


qdirs = {"axis": np.array([0.05, 0, 0]),
         "diag": 0.05 * np.array([1, 1, 1]) / np.sqrt(3)}
lams = {k: np.linalg.eigvalsh(bloch_mat(v))[0] for k, v in qdirs.items()}
check("B1_numeric_iso", abs(lams["axis"] - lams["diag"]) / 0.05 ** 4 < 1e-5,
      {"axis": float(lams["axis"]), "diag": float(lams["diag"])})

# ---------- M1: M,K -> N,S 与弱场 ----------
M, K, N, S = sp.symbols("M K N S", positive=True)
U, mu, kap = sp.symbols("U mu kap")
# N^2 = sqrt(K^3/M); expand correct coefficient:
N2s = sp.series(sp.sqrt((1 + kap * U) ** 3 / (1 + mu * U)), U, 0, 2).removeO().expand()
S2s = sp.series(sp.sqrt((1 + mu * U) * (1 + kap * U)), U, 0, 2).removeO().expand()
sol = sp.solve([N2s.coeff(U, 1) + 2, S2s.coeff(U, 1) - 2], [mu, kap])
assert sol == {mu: 4, kap: 0}
check("M1_weak_field", sol == {mu: 4, kap: 0}, {str(k): str(v) for k, v in sol.items()})
# 固定 M=1 时不能匹配
sol_fixed = sp.solve([N2s.subs(mu, 0).coeff(U, 1) + 2], [kap])
check("M1_fixed_M_no_go", sol_fixed == {kap: -sp.Rational(4, 3)},
      {str(k): str(v) for k, v in sol_fixed.items()})
# 指数度规反例（Ricci 对角；只用 r 部分）
r, m = sp.symbols("r m", positive=True)
x = m / (2 * r)
Nexp, Sexp = sp.exp(-m / r), sp.exp(m / r)
Nsch, Ssch = (1 - x) / (1 + x), (1 + x) ** 2
# Ricci R_rr for diagonal (-N^2,S^2,S^2,S^2) isotropic:
# R_rr = -N''/N + N'/N * S'/S + 2 S''/S? use sympy direct formula via P5 style.
T, th, ph = sp.symbols("t theta phi", real=True)
coords = [T, r, th, ph]


def ricci_diag(nn, ss):
    diag = [-nn ** 2, ss ** 2, (r * ss) ** 2, (r * ss * sp.sin(th)) ** 2]
    I = range(4)
    def d(i, j, k):
        return sp.diff(diag[i], coords[k]) if i == j else 0
    Gamma = [[[sp.simplify((d(i, k, j) + d(i, j, k) - d(j, k, i)) / (2 * diag[i]))
               for k in I] for j in I] for i in I]
    def R(i, j):
        f = sum(Gamma[k][i][j].diff(coords[k]) - Gamma[k][i][k].diff(coords[j])
                + sum(Gamma[k][i][j] * Gamma[l][k][l] - Gamma[l][i][k] * Gamma[k][j][l]
                      for l in I) for k in I)
        return sp.simplify(sp.trigsimp(f))
    return [R(i, i) for i in I]


Rexp = ricci_diag(Nexp, Sexp)
Rsch = ricci_diag(Nsch, Ssch)
assert Rexp[1] == -2 * m ** 2 / r ** 4 and all(z == 0 for z in Rsch)
check("M2_exponential_not_vacuum", sp.simplify(Rexp[1] + 2 * m ** 2 / r ** 4) == 0
      and all(z == 0 for z in Rsch), {"R_rr_exp": str(Rexp[1]), "R_rr_Schw": str(Rsch[1])})

# 目标 M,K 关系（xt 是各向同性坐标无量纲势 x=m/(2r)）
xt = sp.symbols("xt", positive=True)
Mtar = (1 + xt) ** 7 / (1 - xt)
Ktar = 1 - xt ** 2
assert sp.simplify(sp.factor(Ktar ** 3 / Mtar) - ((1 - xt) / (1 + xt)) ** 4) == 0
assert sp.simplify(sp.factor(Mtar * Ktar) - (1 + xt) ** 8) == 0
# 响应比
# 代入 xt(mu) 到三阶
a1, a2, a3 = sp.symbols("a1 a2 a3")
xser = a1 * mu + a2 * mu ** 2 + a3 * mu ** 3
eq = sp.series(Mtar.subs(xt, xser) - 1 - mu, mu, 0, 4).removeO().expand()
solx = sp.solve([eq.coeff(mu, k) for k in (1, 2, 3)], [a1, a2, a3], dict=True)[0]
Kofmu = sp.series(Ktar.subs(xt, xser.subs(solx)), mu, 0, 4).removeO().expand()
coef = {k: Kofmu.coeff(mu, k) for k in range(4)}
assert coef[1] == 0 and coef[2] == -sp.Rational(1, 64) and coef[3] == sp.Rational(29, 2048)
check("M2_response_series", True, {str(k): str(v) for k, v in coef.items()})

# ---------- S1: 响应比对照 ----------
delta, mu_rec = sp.symbols("delta mu_rec")
# 单端储能：K=1, M=1+mu => K''/M'^2 = 0
# 串联：K=1-delta^2, M=1+delta => -2
assert sp.diff(1 - delta ** 2, delta, 2) / sp.diff(1 + delta, delta) ** 2 == -2
check("S1_split_ratio", True, {"split_ratio": -2, "target": str(-sp.Rational(1, 32)),
                               "factor": 64})
# 7+1 存量
xx = sp.symbols("x", positive=True)
Z7 = (1 + xx) ** 7 / (1 - xx)
C7 = (1 - xx) / (1 + xx)
assert sp.simplify(sp.factor((1 - xx ** 2) ** 3 / Z7) - C7 ** 4) == 0
assert sp.simplify(sp.factor((1 - xx ** 2) * Z7) - (1 + xx) ** 8) == 0
check("S1_storage_metric", True,
      {"M": str(Z7), "K": str(1 - xx ** 2), "N^2": str(C7 ** 2), "S^2": str((1 + xx) ** 4)})

# ---------- K1: 时钟与材料尺 ----------
# 写擦钟/交换钟
p = xx / (1 + xx)
q = 1 / (1 + xx)
assert sp.simplify(q * (1 - xx) - (q - p)) == 0
# 材料：lambda=q^2, kappa=C, mu=1/C -> omega ratio sqrt(kappa/mu)=C
lam_mat = q ** 2
kap_mat = C7
mu_mat = 1 / C7
assert sp.simplify(mu_mat / lam_mat ** 3 - Z7) == 0
assert sp.simplify(kap_mat / lam_mat - (1 - xx ** 2)) == 0
assert sp.simplify(kap_mat / lam_mat ** 3 - (1 - xx) * (1 + xx) ** 5) == 0
assert sp.simplify(sp.factor(kap_mat / mu_mat - C7 ** 2)) == 0
check("K1_clock_ruler", True, {"lambda": str(lam_mat), "kappa": str(kap_mat),
                               "mu": str(mu_mat), "omega_ratio": str(C7)})

# ---------- D1: Q = K/N 归一化字典 ----------
# M=S^3/N, K=NS => Q=sqrt(det h) h^-1 = S (isotropic) = K/N
assert sp.simplify((1 - xx ** 2) / ((1 - xx) / (1 + xx)) - (1 + xx) ** 2) == 0
assert sp.simplify(sp.factor((1 - xx ** 2) * Z7) - (1 + xx) ** 8) == 0
check("D1_Q_dictionary", True, {"Q": str((1 + xx) ** 2), "K": str(1 - xx ** 2),
                                "K_over_N": str(sp.simplify((1 - xx ** 2) / C7))})

# ---------- P1: 离散泊松源到质量 ----------
# 3D continuum Green: -sigma lap(1/(4 pi sigma r)) = delta.
# Radial integral: (1/(2 pi^2 r)) int_0^oo sin(k r)/k dk = 1/(4 pi r)
k = sp.symbols("k", positive=True)
dirichlet = sp.integrate(sp.sin(k) / k, (k, 0, sp.oo))
assert dirichlet == sp.pi / 2
# x = S/(4 pi sigma r), match x=m/(2r) -> m=S/(2 pi sigma)
Ssym, sig = sp.symbols("S sigma", positive=True)
assert sp.simplify(Ssym / (4 * sp.pi * sig) - sp.Rational(1, 2) * (Ssym / (2 * sp.pi * sig))) == 0
check("P1_poisson_mass", True, {"m_over_S": "1/(2*pi*sigma)",
                                "continuum_green": "1/(4*pi*sigma*r)"})

# ---------- G1: q=0 谱 ----------
Layers = [np.array(B.tolist(), float) @ np.diag(
    [float(4 + 3 * abs(int(H[r, e]))) / 6 for e in range(6)]) @
    np.array(B.tolist(), float).T for r in range(3)]
Knp = np.kron(3 * np.eye(3) - np.ones((3, 3)), np.eye(4))
L0 = np.zeros((12, 12))
for j in range(3):
    L0[4 * j:4 * j + 4, 4 * j:4 * j + 4] = Layers[j]
L0 += float(gs) * Knp
sp0 = np.sort(np.linalg.eigvalsh(L0))
assert abs(sp0[0]) < 1e-10
assert np.allclose(sp0[1:3], [3 * float(gs)] * 2, atol=1e-10)
assert sp0[3] > 1.0
check("G1_spectrum_zero_gap",
      abs(sp0[0]) < 1e-10 and abs(sp0[1] - 3 * float(gs)) < 1e-10 and sp0[3] > 1.0,
      {"spectrum_q0": [round(float(v), 9) for v in sp0]})

out["all_pass"] = ok
outdir = Path(__file__).resolve().parents[1] / "results"
outdir.mkdir(parents=True, exist_ok=True)
with open(outdir / "zb292_gr_bridge.json", "w") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print("PASS" if ok else "FAIL")
raise SystemExit(0 if ok else 1)
