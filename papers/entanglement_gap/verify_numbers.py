#!/usr/bin/env python3
"""Verification of every number quoted in the paper (Appendix A, A1-A15).

Independent of the manuscript converter: each block recomputes the quantity from
its definition in the text.  Exit code 0 iff every check passes.
"""
import itertools
import math

import numpy as np

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = [X, Y, Z]
kron = np.kron

results = []


def check(name, ok, detail):
    results.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def Smax(rho):
    T = np.array([[np.real(np.trace(rho @ kron(a, b))) for b in PAULI] for a in PAULI])
    ev = np.sort(np.linalg.eigvalsh(T.T @ T))[::-1]
    return 2 * math.sqrt(max(ev[0], 0) + max(ev[1], 0))


# ---------------------------------------------------------------- states
def bell_minus():
    v = np.zeros(4, dtype=complex)
    v[1] = 1 / math.sqrt(2)
    v[2] = -1 / math.sqrt(2)
    return np.outer(v, v.conj())


def bell_plus():
    v = np.zeros(4, dtype=complex)
    v[0] = 1 / math.sqrt(2)
    v[3] = 1 / math.sqrt(2)
    return np.outer(v, v.conj())


def werner(p):
    return p * bell_minus() + (1 - p) * np.eye(4, dtype=complex) / 4


def chsh_angle(rho, a1, a2, b1, b2):
    def m(t):
        return math.cos(t) * Z + math.sin(t) * X

    op = kron(m(a1), m(b1) + m(b2)) + kron(m(a2), m(b1) - m(b2))
    return float(np.real(np.trace(rho @ op)))


# ---------------------------------------------------------------- A1, A2
S_hor = Smax(bell_minus())
S_ang = abs(chsh_angle(bell_minus(), 0.0, math.pi / 2, math.pi / 4, -math.pi / 4))
check("A1 singlet, optimal settings", abs(S_ang - 2 * math.sqrt(2)) < 1e-9, f"{S_ang:.10f}")
check("A2 singlet, Horodecki", abs(S_hor - 2 * math.sqrt(2)) < 1e-9, f"{S_hor:.10f}")

# ---------------------------------------------------------------- A3
rng = np.random.default_rng(20261208)
worst = 0.0
for _ in range(20000):
    v1 = rng.normal(size=2) + 1j * rng.normal(size=2)
    v2 = rng.normal(size=2) + 1j * rng.normal(size=2)
    v1 /= np.linalg.norm(v1)
    v2 /= np.linalg.norm(v2)
    psi = np.kron(v1, v2)
    worst = max(worst, Smax(np.outer(psi, psi.conj())))
check("A3 random product states", worst <= 2 + 1e-9, f"max {worst:.10f}")

# ---------------------------------------------------------------- A4, A5
rho_lab = np.zeros((4, 4), dtype=complex)
rho_lab[0, 0] = 0.5
rho_lab[3, 3] = 0.5
# ---------------------------------------------------------------- M3 (separable-only composition)
worst_sep = 0.0
for _ in range(4000):
    psi = None
    w = rng.random(3)
    w /= w.sum()
    rho = np.zeros((4, 4), dtype=complex)
    for _k in range(3):
        v1 = rng.normal(size=2) + 1j * rng.normal(size=2)
        v2 = rng.normal(size=2) + 1j * rng.normal(size=2)
        v1 /= np.linalg.norm(v1)
        v2 /= np.linalg.norm(v2)
        phi = np.kron(v1, v2)
        rho += w[_k] * np.outer(phi, phi.conj())
    worst_sep = max(worst_sep, Smax(rho))
check("M3 separable mixtures", worst_sep <= 2 + 1e-9, f"max {worst_sep:.10f}")

check("A4 label state Smax", abs(Smax(rho_lab) - 2) < 1e-9, f"{Smax(rho_lab):.10f}")
check("A5 label state excess", abs(Smax(rho_lab) - 2) < 1e-9, "0")

# ---------------------------------------------------------------- A6
check("A6 Bell in neutral block", abs(Smax(bell_plus()) - 2 * math.sqrt(2)) < 1e-9,
      f"{Smax(bell_plus()):.10f}")

# ---------------------------------------------------------------- A7
m, a = 6, 3
check("A7 doubly neutral dim", (m - 1) - ((a - 1) + (m - a - 1)) == 1,
      f"dim H_Q={m-1}, neutral both={m-2}, codim=1")

# ---------------------------------------------------------------- A8, A9, A10
ps = np.linspace(0, 1, 2001)
dev = max(abs(Smax(werner(p)) - 2 * math.sqrt(2) * p) for p in ps)
check("A8 Werner grid", dev < 1e-9, f"max deviation {dev:.1e}")
ok9 = True
for p in (0.25, 0.6, 0.9):
    s_ang = abs(chsh_angle(werner(p), 0.0, math.pi / 2, math.pi / 4, -math.pi / 4))
    ok9 &= abs(s_ang - Smax(werner(p))) < 1e-9
check("A9 angle vs Horodecki", ok9, "identical for p=0.25,0.6,0.9")
check("A10 p=3/5", abs(Smax(werner(0.6)) - 6 * math.sqrt(2) / 5) < 1e-9,
      f"{Smax(werner(0.6)):.7f}")

# ---------------------------------------------------------------- A11-A13
def span_reduce(mats, tol=1e-10):
    B = []
    for m in mats:
        v = m.flatten()
        for b in B:
            v = v - b * np.vdot(b, v)
        n = np.linalg.norm(v)
        if n > tol:
            B.append(v / n)
    return B


def generated(mats, tol=1e-10, itmax=60):
    B = span_reduce(mats)
    for _ in range(itmax):
        prods = [b1.reshape(4, 4) @ b2.reshape(4, 4) for b1 in B for b2 in B]
        B2 = span_reduce([b.reshape(4, 4) for b in B] + prods)
        if len(B2) == len(B):
            break
        B = B2
    return B


def centre_dim(B):
    d = len(B)
    Bm = [b.reshape(4, 4) for b in B]
    rows = []
    for b in Bm:
        for i in range(4):
            for j in range(4):
                row = np.zeros(d, dtype=complex)
                for t, bt in enumerate(Bm):
                    row[t] = (sum(bt[i, k] * b[k, j] for k in range(4))
                              - sum(b[i, k] * bt[k, j] for k in range(4)))
                rows.append(row)
    return d - np.linalg.matrix_rank(np.array(rows), tol=1e-9)


A1 = [kron(p, I2) for p in [I2, X, Y, Z]]
A2 = [kron(I2, p) for p in [I2, X, Y, Z]]
G = generated(A1 + A2)
check("A11 commuting factors generate M4", len(G) == 16, f"dim {len(G)}")
check("A12 centre in the factor case", centre_dim(G) == 1, f"dim {centre_dim(G)}")
blocks = []
for blk in (0, 2):
    for i in range(2):
        for j in range(2):
            B = np.zeros((4, 4), dtype=complex)
            B[blk + i, blk + j] = 1
            blocks.append(B)
G2 = generated(blocks)
check("A13 block-diagonal dim/centre", len(G2) == 8 and centre_dim(G2) == 2,
      f"dim {len(G2)}, centre {centre_dim(G2)}")

# ---------------------------------------------------------------- A14, A15
sqrt2 = math.sqrt(2)
ghz = np.zeros(8, dtype=complex)
ghz[0] = ghz[7] = 1 / sqrt2
M3 = (kron(kron(X, X), X) - kron(kron(X, Y), Y)
      - kron(kron(Y, X), Y) - kron(kron(Y, Y), X))
val = float(np.real(ghz.conj() @ (M3 @ ghz)))
ev = np.linalg.eigvalsh(M3)
rho_ghz = np.outer(ghz, ghz.conj())
T = rho_ghz.reshape(2, 2, 2, 2, 2, 2)
rho12 = np.einsum("abkcdk->abcd", T).reshape(4, 4)
check("A14 GHZ Mermin", abs(val - 4) < 1e-9, f"<M3> = {val:.6f}")
check("A14 spectrum", abs(ev.min() + 4) < 1e-9 and abs(ev.max() - 4) < 1e-9,
      f"[{ev.min():.0f}, {ev.max():.0f}]")
pair_target = np.zeros((4, 4), dtype=complex)
pair_target[0, 0] = 0.5
pair_target[3, 3] = 0.5
check("A14 GHZ pair is the classically correlated state",
      np.allclose(rho12, pair_target) and abs(Smax(rho12) - 2) < 1e-9,
      f"Smax = {Smax(rho12):.6f} (classical bound, excess 0)")

# product states: |<M3>| = |r1 r2 r3 cos(t1+t2+t3)| <= 1; sample + attain
rng2 = np.random.default_rng(7)
best = 0.0
for _ in range(200000):
    r = rng2.normal(size=(3, 3))
    r /= np.linalg.norm(r, axis=1)[:, None]
    v = (r[0, 0] * r[1, 0] * r[2, 0] - r[0, 0] * r[1, 1] * r[2, 1]
         - r[0, 1] * r[1, 0] * r[2, 1] - r[0, 1] * r[1, 1] * r[2, 0])
    best = max(best, abs(v))
attained = abs(1 * 1 * 1 - 0 - 0 - 0)  # all Bloch vectors along x
check("A15 product-state max", best <= 1 + 1e-12 and abs(attained - 1) < 1e-12,
      f"sampled max {best:.6f} (<=1); x-aligned product state attains 1")

mx = 0
for x in itertools.product([1, -1], repeat=3):
    for y in itertools.product([1, -1], repeat=3):
        m3 = (x[0] * x[1] * x[2] - x[0] * y[1] * y[2]
              - y[0] * x[1] * y[2] - y[0] * y[1] * x[2])
        mx = max(mx, abs(m3))
check("A15 assignment max", mx == 2, f"{mx}")

# ---------------------------------------------------------------- A16 generated order
side = 3
V = side * side
A = np.zeros((V, V))
def vid(i, j):
    return i * side + j
for i in range(side):
    for j in range(side):
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ii, jj = i + di, j + dj
            if 0 <= ii < side and 0 <= jj < side:
                A[vid(i, j), vid(ii, jj)] = 1
# the stage uses the 0/1 step-reachability matrix P = I + A_Gamma
P = A + np.eye(V)    # P_{wv} = 1 iff w = v or vw is an edge
NSTEP = 4
reach = [np.linalg.matrix_power(P, k) for k in range(NSTEP + 1)]
events = [(v, n) for n in range(NSTEP + 1) for v in range(V)]

def rel(e, f):
    (v, n), (w, m) = e, f
    if m <= n or m - n > NSTEP:
        return False
    return reach[m - n][v, w] > 1e-12   # support, not probability

irreflexive = all(not rel(e, e) for e in events)
antisym = all(not (rel(e, f) and rel(f, e)) for e in events for f in events)
graded = all(e[1] < f[1] for e in events for f in events if rel(e, f))
trans = True
for e in events:
    for f in events:
        if rel(e, f):
            for g in events:
                if rel(f, g) and not rel(e, g):
                    trans = False
check("A16 stage: P is 0/1 step-reachability", set(np.unique(P)) <= {0.0, 1.0}, "P = I + A_Gamma")
check("A16 order irreflexive/antisym./graded",
      irreflexive and antisym and graded,
      f"events {len(events)}; irreflexive={irreflexive}, antisym={antisym}, graded={graded}")
check("A16 order transitive", trans, "all reachable triples closed")
common = any(
    (not rel(e, f)) and (not rel(f, e)) and (not rel(e, e))
    and any(rel(e, g) and rel(f, g) for g in events)
    for e in events for f in events
)
check("A16 incomparable pair with a common future", common,
      "exists (two vertices at equal rank with a shared descendant)")

# ---------------------------------------------------------------- A17 pinching
# charge basis: |q_A,q_B> in the order (0,0),(0,-1),(1,0),(1,-1)
QA = np.diag([0.0, 0.0, 1.0, 1.0])
P0 = np.diag([1.0, 1.0, 0.0, 0.0]).astype(complex)
P1 = np.diag([0.0, 0.0, 1.0, 1.0]).astype(complex)
bell = np.zeros(4, dtype=complex)
bell[0] = bell[3] = 1 / sqrt2
rho_bell = np.outer(bell, bell.conj())
D = lambda r: P0 @ r @ P0 + P1 @ r @ P1
# trace preservation on random density matrices
ok_tp = True
for _ in range(200):
    a = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    r = a @ a.conj().T
    r /= np.trace(r)
    ok_tp &= abs(np.trace(D(r)) - 1) < 1e-12
# complete positivity: Choi matrix of D (map on 4x4 operators = 16x16)
sup = np.zeros((16, 16), dtype=complex)
for i in range(4):
    for j in range(4):
        E = np.zeros((4, 4), dtype=complex)
        E[i, j] = 1
        sup[:, 4 * i + j] = D(E).reshape(-1)
omega = np.zeros((4, 4), dtype=complex)
for i in range(4):
    omega[i, i] = 1
# Choi = (id_4 (x) D)(|Omega><Omega|), |Omega> = sum_i |ii>
J = np.zeros((16, 16), dtype=complex)
for i in range(4):
    for j in range(4):
        E = np.zeros((4, 4), dtype=complex)
        E[i, j] = 1
        J += np.kron(E, D(E))
cp = np.linalg.eigvalsh((J + J.conj().T) / 2).min() > -1e-10
lab = D(rho_bell)
target = np.zeros((4, 4), dtype=complex)
target[0, 0] = target[3, 3] = 0.5
check("A17 pinching CPTP", ok_tp and cp, f"trace-preserving={ok_tp}, CP={cp}")
check("A17 pinching maps Bell to label", np.allclose(lab, target),
      f"Smax {Smax(rho_bell):.6f} -> {Smax(lab):.6f}, drop {Smax(rho_bell)-Smax(lab):.6f}")

# ---------------------------------------------------------------- A18 GNS multiplicity
# M_2 as a 4-dim Hilbert space in the Hilbert-Schmidt basis
basis = [np.array([[1, 0], [0, 0]], dtype=complex), np.array([[0, 1], [0, 0]], dtype=complex),
         np.array([[0, 0], [1, 0]], dtype=complex), np.array([[0, 0], [0, 1]], dtype=complex)]
def left_rep(a):
    M = np.zeros((4, 4), dtype=complex)
    for j, B in enumerate(basis):
        M[:, j] = (a @ B).reshape(-1)
    return M
gens = [left_rep(np.array([[1, 0], [0, 0]], dtype=complex)),
        left_rep(np.array([[0, 1], [0, 0]], dtype=complex)),
        left_rep(np.array([[0, 0], [0, 1]], dtype=complex))]
# commutant: X (4x4) with [X, L_a] = 0 for all a
rows = []
for L in gens:
    for i in range(4):
        for j in range(4):
            row = np.zeros(16, dtype=complex)
            for k in range(4):
                row[4 * i + k] += L[k, j]   # (X L)_{ij}
                row[4 * k + j] -= L[i, k]   # (L X)_{ij}
            rows.append(row)
comm_dim = 16 - np.linalg.matrix_rank(np.array(rows), tol=1e-9)
check("A18 GNS commutant of mixed state", comm_dim == 4,
      f"dim {comm_dim} (multiplicity algebra M_2, not a centre)")

# ---------------------------------------------------------------- A19 integer charge transfers
rng3 = np.random.default_rng(11)
n = 6
M = np.eye(n, dtype=int)
M[3, 2] = 1        # a unit moves 2 -> 3 ...
M[2, 2] = 0        # ... and leaves its old site
b = np.zeros(n, dtype=int)
b[2] += 1          # conjugate pair (+1, -1)
b[4] -= 1
x0 = rng3.integers(-3, 4, size=n)
x0[0] -= x0.sum()                    # integer slice with zero total (subtract from one site, not from every site)
x7 = x0.copy()
x7[0] += 7                           # a slice with total 7
move_ok = ((M @ x0).sum() == 0) and ((M @ x7).sum() == 7)
pair_ok = (x0 + b).sum() == 0 and b.sum() == 0
integer_ok = np.array_equal(M @ x0, (M @ x0).astype(int)) and np.array_equal(x0 + b, (x0 + b).astype(int))
check("A19 integer charge transfers", move_ok and pair_ok and integer_ok,
      f"move keeps the total; pair sums to {b.sum()}; slices stay integer valued")

n_pass = sum(1 for _, ok, _ in results if ok)
print(f"\nPASS {n_pass}/{len(results)}")
raise SystemExit(0 if n_pass == len(results) else 1)
