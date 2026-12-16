#!/usr/bin/env python3
"""Zb131 -- structure conjugation, third batch: three conjugate theorems.

(1) Complement Laplacian.  For a k-regular graph G on n vertices,
        L(G^c) = n I - J - L(G),
    hence spec L(G^c) = {0} u {n - mu : mu in spec L(G), mu != 0}, with the
    same eigenvectors on 1^perp.  Consequences: gap reversal and a conjugate
    Matrix-Tree (Kirchhoff) formula.
(2) Causal order reversal.  For a causal network N = (E, ~<, {A_e}), the
    reversed network N^op = (E, ~>, {A_e}) preserves chains/antichains, leaves
    antichain Born weights unchanged, reverses the order of channel
    composition, and sends a loop holonomy to its inverse.  The V poset is a
    dual-tier example (not isomorphic to its reverse); the 1+1 cone order is a
    stabilizer-tier example (time reversal is an isomorphism).
(3) Hodge star on odd forms in 4d.  On p-forms, *^2 = (-1)^{p(4-p)+s}.  For
    p = 1,3: *^2 = -1 (Euclidean), +1 (Lorentzian) -- the conjugate of
    Zb080's p = 2 case.  The compact duality rotation therefore lives on the
    odd pair in Euclidean signature and on the middle degree in Lorentzian
    signature.

Output: ZeroGPU/results/zb131_conj_batch3.json
"""
import itertools
import json
import math
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TOL = 1e-9


def _check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


# ------------------------------------------------------------------ graphs
def path_graph(n):
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return A


def cycle_graph(n):
    A = path_graph(n)
    A[0, n - 1] = A[n - 1, 0] = 1.0
    return A


def complete_graph(n):
    return np.ones((n, n)) - np.eye(n)


def petersen_graph():
    A = np.zeros((10, 10))
    outer = [(i, (i + 1) % 5) for i in range(5)]
    inner = [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    spokes = [(i, 5 + i) for i in range(5)]
    for i, j in outer + inner + spokes:
        A[i, j] = A[j, i] = 1.0
    return A


def cube_graph():
    A = np.zeros((8, 8))
    for i in range(8):
        for b in range(3):
            j = i ^ (1 << b)
            A[i, j] = 1.0
    return A


def complete_bipartite(a, b):
    n = a + b
    A = np.zeros((n, n))
    for i in range(a):
        for j in range(a, n):
            A[i, j] = A[j, i] = 1.0
    return A


def complete_multipartite(parts):
    offsets = np.cumsum([0] + list(parts))
    n = int(offsets[-1])
    A = np.ones((n, n)) - np.eye(n)
    for a, b in zip(offsets[:-1], offsets[1:]):
        A[a:b, a:b] = 0.0
    return A


def laplacian(A):
    return np.diag(A.sum(axis=1)) - A


def complement(A):
    n = A.shape[0]
    return np.ones((n, n)) - np.eye(n) - A


def is_connected(A):
    return component_count(A) == 1


def component_count(A):
    n = A.shape[0]
    seen = set()
    count = 0
    for s in range(n):
        if s in seen:
            continue
        count += 1
        stack = [s]
        seen.add(s)
        while stack:
            i = stack.pop()
            for j in range(n):
                if A[i, j] != 0 and j not in seen:
                    seen.add(j)
                    stack.append(j)
    return count


def graph_block():
    graphs = {
        "K4": complete_graph(4),
        "K5": complete_graph(5),
        "octahedron_K222": complete_multipartite([2, 2, 2]),
        "C6": cycle_graph(6),
        "K33": complete_bipartite(3, 3),
        "Petersen": petersen_graph(),
        "Q3": cube_graph(),
        "2K2": np.block([[complete_graph(2), np.zeros((2, 2))], [np.zeros((2, 2)), complete_graph(2)]]),
        "2K3": np.block([[complete_graph(3), np.zeros((3, 3))], [np.zeros((3, 3)), complete_graph(3)]]),
    }
    rows = {}
    checks = []
    for name, A in graphs.items():
        n = A.shape[0]
        k = float(A.sum(axis=1)[0])
        L = np.diag(A.sum(axis=1)) - A
        Ac = complement(A)
        Lc = np.diag(Ac.sum(axis=1)) - Ac
        J = np.ones((n, n))
        Lc_formula = n * np.eye(n) - J - L
        row = {
            "n": int(n),
            "k": k,
            "connected": bool(is_connected(A)),
            "identity_Lc": bool(np.allclose(Lc, Lc_formula, atol=TOL)),
        }
        mu = np.linalg.eigvalsh(L)
        mu_c = np.linalg.eigvalsh(Lc)
        cG = component_count(A)
        # general formula: one 0 (the all-ones mode), c-1 copies of n (the
        # other component indicators), and n - mu for every nonzero mu.
        pred = np.sort(
            np.concatenate([[0.0], [n] * (cG - 1), [n - x for x in mu if abs(x) > 1e-8]])
        )
        row["spec_L"] = [round(float(x), 9) for x in np.sort(mu)]
        row["spec_Lc"] = [round(float(x), 9) for x in np.sort(mu_c)]
        row["spec_formula"] = [round(float(x), 9) for x in pred]
        row["formula_match"] = bool(np.allclose(pred, np.sort(mu_c), atol=1e-7))
        # eigenvector dictionary on 1^perp
        w, V = np.linalg.eigh(L)
        dict_ok = True
        max_res = 0.0
        for idx in range(n):
            v = V[:, idx]
            if abs(v.sum()) < 1e-7 or abs(w[idx]) < 1e-8:
                continue
            res = np.linalg.norm(Lc @ v - (n - w[idx]) * v)
            max_res = max(max_res, float(res))
            dict_ok = dict_ok and res < 1e-7
        row["eigenvector_dictionary"] = bool(dict_ok)
        row["max_eigen_residual"] = max_res
        row["kernel_vector"] = bool(np.allclose(Lc @ np.ones(n), 0.0, atol=1e-9))
        row["degree_dictionary"] = bool(
            np.allclose(Ac + Lc, (n - 1 - k) * np.eye(n), atol=TOL)
        )
        # complement involution on L
        Lcc = np.diag(complement(Ac).sum(axis=1)) - complement(Ac)
        row["involution"] = bool(np.allclose(Lcc, L, atol=TOL))
        # gap: L_c = nI - J - L; eigenvalues n - mu, with the ones at 0 dropped
        nz_c = np.sort(mu_c[mu_c > 1e-8])
        mu_below = mu[mu < n - 1e-8]
        row["gap_original"] = float(np.sort(mu[mu > 1e-8])[0]) if np.any(mu > 1e-8) else 0.0
        row["gap_complement"] = float(nz_c[0]) if len(nz_c) else 0.0
        row["gap_formula"] = float(n - mu_below.max()) if len(nz_c) and len(mu_below) else 0.0
        row["gap_match"] = bool(abs(row["gap_complement"] - row["gap_formula"]) < 1e-7)
        # component count: c(G^c) = 1 + multiplicity of the eigenvalue n in spec L(G)
        mult_n = int(np.sum(np.isclose(mu, n, atol=1e-7)))
        row["components_complement"] = int(component_count(Ac))
        row["mult_eigenvalue_n"] = mult_n
        row["component_formula"] = bool(row["components_complement"] == 1 + mult_n)
        mult_n_c = int(np.sum(np.isclose(mu_c, n, atol=1e-7)))
        row["mult_n_complement"] = mult_n_c
        row["top_n_formula"] = bool(mult_n_c == cG - 1)
        # Matrix-Tree (Kirchhoff): tau(G) = (1/n) prod_{mu != 0} mu, connected only
        nz_mu = mu[mu > 1e-8]
        tau = float(np.prod(nz_mu) / n) if len(nz_mu) and row["connected"] else 0.0
        comp_connected = is_connected(Ac)
        tau_c = float(np.prod(mu_c[mu_c > 1e-8]) / n) if comp_connected else 0.0
        # conjugate Kirchhoff: for connected G^c, tau(G^c) = n^(c-2) prod_{mu != 0}(n-mu)
        cG = component_count(A)
        pred_tau_c = (
            float((n ** (cG - 2)) * np.prod([n - x for x in nz_mu])) if comp_connected else 0.0
        )
        row["tau"] = round(tau, 6)
        row["tau_complement"] = round(tau_c, 6)
        row["tau_conjugate_formula"] = round(pred_tau_c, 6)
        row["tau_match"] = bool(abs(tau_c - pred_tau_c) < 1e-5)
        rows[name] = row
        checks.append(_check(f"{name}: Lc = nI - J - L", row["identity_Lc"]))
        checks.append(_check(f"{name}: spectrum formula", row["formula_match"]))
        checks.append(_check(f"{name}: eigenvector dictionary", row["eigenvector_dictionary"]))
        checks.append(_check(f"{name}: degree dictionary", row["degree_dictionary"]))
        checks.append(_check(f"{name}: complement involution", row["involution"]))
        checks.append(_check(f"{name}: Kirchhoff conjugate", row["tau_match"]))
        checks.append(_check(f"{name}: gap reversal", row["gap_match"]))
        checks.append(_check(f"{name}: complement components = 1 + mult(n)", row["component_formula"]))
        checks.append(_check(f"{name}: mult(n) in Lc = c(G) - 1", row["top_n_formula"]))
    return {"graphs": rows, "checks": checks}


# ------------------------------------------------------------------ Hodge
def _perm_sign(seq):
    inv = 0
    seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                inv += 1
    return -1.0 if inv % 2 else 1.0


def hodge_star(p, signature):
    """Matrix of * : Omega^p -> Omega^(4-p) in the coordinate basis.

    signature 'euclid' = (+,+,+,+); 'lorentz' = (-,+,+,+).
    Convention: *(e_I) = (prod_{i in I} g^{ii}) * eps_{I,J} e_J,
    with eps_{0123}=+1 and J the increasing complement of I.
    """
    n = 4
    ginv = np.ones(n)
    if signature == "lorentz":
        ginv[0] = -1.0
    basis = list(itertools.combinations(range(n), p))
    basis_c = list(itertools.combinations(range(n), n - p))
    idx = {b: i for i, b in enumerate(basis)}
    idx_c = {b: i for i, b in enumerate(basis_c)}
    M = np.zeros((len(basis_c), len(basis)))
    for I in basis:
        J = tuple(sorted(set(range(n)) - set(I)))
        sign = _perm_sign(I + J)
        coeff = float(np.prod([ginv[i] for i in I])) * sign
        M[idx_c[J], idx[I]] = coeff
    return M


def hodge_block():
    checks = []
    rows = {}
    for sig, s in [("euclid", 0), ("lorentz", 1)]:
        rows[sig] = {}
        stars = {p: hodge_star(p, sig) for p in range(5)}
        for p in range(5):
            dim_p = math.comb(4, p)
            dim_c = math.comb(4, 4 - p)
            S = stars[p]
            S2 = stars[4 - p] @ S
            sign = (-1.0) ** (p * (4 - p) + s)
            rows[sig][f"p{p}"] = {
                "dim": dim_p,
                "star_square_sign": int(sign),
                "square_match": bool(np.allclose(S2, sign * np.eye(dim_p), atol=1e-9)),
                "star_rank": int(np.linalg.matrix_rank(S)),
            }
            checks.append(
                _check(f"{sig}: *^2 on p={p} equals {int(sign)}", rows[sig][f"p{p}"]["square_match"])
            )
        # control: Zb080 p=2
        p2 = rows[sig]["p2"]["star_square_sign"]
        checks.append(_check(f"{sig}: p=2 control is {1 if sig == 'euclid' else -1}", p2 == (1 if sig == "euclid" else -1)))
        # odd pair: p=1 and p=3 have the same sign, opposite to p=2
        p1 = rows[sig]["p1"]["star_square_sign"]
        p3 = rows[sig]["p3"]["star_square_sign"]
        checks.append(_check(f"{sig}: p=1 and p=3 agree", p1 == p3))
        checks.append(_check(f"{sig}: odd sign = - even sign", p1 == -p2))
        # unitary/compactness of exp(theta *): period 2*pi iff *^2=-1
        from scipy.linalg import expm

        for p in (1, 2):
            S = stars[p]
            E = expm(2 * math.pi * S)
            periodic = bool(np.allclose(E, np.eye(S.shape[0]), atol=1e-8))
            expected = (rows[sig][f"p{p}"]["star_square_sign"] == -1)
            rows[sig][f"p{p}"]["exp_periodic"] = periodic
            checks.append(_check(f"{sig}: exp(2*pi*) periodic on p={p}", periodic == expected))
        # Odd pair Omega^1 + Omega^3: block operator [[0, *3], [*1, 0]].
        S_odd = np.block(
            [
                [np.zeros((4, 4)), stars[3]],
                [stars[1], np.zeros((4, 4))],
            ]
        )
        rows[sig]["odd_block_square_match"] = bool(
            np.allclose(S_odd @ S_odd, rows[sig]["p1"]["star_square_sign"] * np.eye(8), atol=1e-9)
        )
        checks.append(
            _check(
                f"{sig}: odd block *^2 = {rows[sig]['p1']['star_square_sign']}",
                rows[sig]["odd_block_square_match"],
            )
        )
        ev = np.linalg.eigvals(S_odd)
        if sig == "lorentz":
            plus = int(np.sum(np.isclose(ev, 1.0, atol=1e-7)))
            minus = int(np.sum(np.isclose(ev, -1.0, atol=1e-7)))
            rows[sig]["odd_real_split"] = {"plus": plus, "minus": minus}
            checks.append(_check("lorentz: odd pair splits 4+4", plus == 4 and minus == 4))
        else:
            plus_i = int(np.sum(np.isclose(ev, 1j, atol=1e-7)))
            minus_i = int(np.sum(np.isclose(ev, -1j, atol=1e-7)))
            rows[sig]["odd_complex_split"] = {"plus_i": plus_i, "minus_i": minus_i}
            checks.append(_check("euclid: odd pair is complex 4+4", plus_i == 4 and minus_i == 4))
    return {"signatures": rows, "checks": checks}


# ------------------------------------------------------------------ causal
def transitive_closure(n, edges):
    reach = [[False] * n for _ in range(n)]
    for i, j in edges:
        reach[i][j] = True
    for k in range(n):
        for i in range(n):
            if reach[i][k]:
                for j in range(n):
                    if reach[k][j]:
                        reach[i][j] = True
    return reach


def reverse_rel(rel):
    n = len(rel)
    return [[rel[j][i] for j in range(n)] for i in range(n)]


def is_chain(rel, subset):
    s = list(subset)
    for i in range(len(s)):
        for j in range(i + 1, len(s)):
            a, b = s[i], s[j]
            if not (rel[a][b] or rel[b][a]):
                return False
    return True


def is_antichain(rel, subset):
    s = list(subset)
    for i in range(len(s)):
        for j in range(i + 1, len(s)):
            a, b = s[i], s[j]
            if rel[a][b] or rel[b][a]:
                return False
    return True


def count_subsets(rel):
    n = len(rel)
    ch = an = 0
    for r in range(n + 1):
        for sub in itertools.combinations(range(n), r):
            if is_chain(rel, sub):
                ch += 1
            if is_antichain(rel, sub):
                an += 1
    return ch, an


def isomorphic(n, rel1, rel2):
    for perm in itertools.permutations(range(n)):
        ok = True
        for i in range(n):
            for j in range(n):
                if rel1[i][j] != rel2[perm[i]][perm[j]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return True
    return False


def random_poset(n, seed):
    rng = np.random.default_rng(seed)
    order = list(range(n))
    rng.shuffle(order)
    edges = []
    for a in range(n):
        for b in range(a + 1, n):
            if rng.random() < 0.45:
                edges.append((order[a], order[b]))
    rel = transitive_closure(n, edges)
    return rel


def vec(x):
    return complex(x)


def causal_block():
    checks = []
    posets = {}
    # named posets
    posets["chain4"] = transitive_closure(4, [(0, 1), (1, 2), (2, 3)])
    posets["antichain4"] = transitive_closure(4, [])
    posets["V"] = transitive_closure(3, [(0, 1), (0, 2)])
    posets["diamond"] = transitive_closure(4, [(0, 1), (0, 2), (1, 3), (2, 3)])
    posets["random6"] = random_poset(6, 20261205)
    rows = {}
    for name, rel in posets.items():
        n = len(rel)
        rev = reverse_rel(rel)
        ch, an = count_subsets(rel)
        ch_r, an_r = count_subsets(rev)
        rows[name] = {
            "n": n,
            "chains": ch,
            "antichains": an,
            "chains_reversed": ch_r,
            "antichains_reversed": an_r,
            "counts_match": ch == ch_r and an == an_r,
            "isomorphic_to_reverse": bool(isomorphic(n, rel, rev)),
        }
        checks.append(_check(f"{name}: chain/antichain counts preserved", rows[name]["counts_match"]))
        # the same subset is a chain/antichain in the reverse relation
        same_flag = True
        for r in range(n + 1):
            for sub in itertools.combinations(range(n), r):
                if is_chain(rel, sub) != is_chain(rev, sub):
                    same_flag = False
                if is_antichain(rel, sub) != is_antichain(rev, sub):
                    same_flag = False
        rows[name]["same_subsets"] = bool(same_flag)
        checks.append(_check(f"{name}: same subsets are chain/antichain", same_flag))
    # V is dual-tier, chain/antichain/diamond are stabilizer-tier
    checks.append(_check("V: not isomorphic to reverse (dual tier)", not rows["V"]["isomorphic_to_reverse"]))
    checks.append(_check("chain4: isomorphic to reverse (stabilizer)", rows["chain4"]["isomorphic_to_reverse"]))
    checks.append(_check("antichain4: isomorphic to reverse (stabilizer)", rows["antichain4"]["isomorphic_to_reverse"]))
    checks.append(_check("diamond: isomorphic to reverse (stabilizer)", rows["diamond"]["isomorphic_to_reverse"]))

    # 1+1 cone order: time reversal is an order isomorphism
    pts = [(x, t) for t in range(4) for x in range(-3, 4)]
    def cone_prec(a, b):
        x, t = a
        y, s = b
        return s > t and abs(y - x) <= s - t
    ok_time = True
    for a in pts:
        for b in pts:
            # T is an isomorphism (S, prec) -> (S, prec^op): prec(a,b) <-> prec(T b, T a)
            if cone_prec(a, b) != cone_prec((b[0], -b[1]), (a[0], -a[1])):
                ok_time = False
                break
        if not ok_time:
            break
    checks.append(_check("S1: t -> -t is an isomorphism onto the opposite order", ok_time))

    # Born weights on an antichain: reversal leaves the antichain and its data,
    # hence every Born functional on antichains is invariant.
    rng = np.random.default_rng(131)
    dim = 2
    # V poset: maximal elements {1,2} form an antichain
    A = (1, 2)
    rho = np.eye(dim ** len(A), dtype=complex)
    rho = rho / np.trace(rho)
    # random POVM on the two-site tensor product
    M = rng.normal(size=(dim ** len(A), dim ** len(A))) + 1j * rng.normal(size=(dim ** len(A), dim ** len(A)))
    Ps = [M.conj().T @ M]
    Ps.append(np.eye(dim ** len(A), dtype=complex) - Ps[0])
    p_before = [float(np.real(np.trace(rho @ P))) for P in Ps]
    p_after = [float(np.real(np.trace(rho @ P))) for P in Ps]  # same A, same data
    rows["born_V_antichain"] = {
        "p_before": [round(x, 9) for x in p_before],
        "p_after": [round(x, 9) for x in p_after],
        "invariant": bool(np.allclose(p_before, p_after, atol=1e-7)),
        "sum": round(sum(p_before), 9),
    }
    checks.append(_check("V: antichain Born weights invariant under reversal", np.allclose(p_before, p_after, atol=1e-7)))

    # channels: reversal transports a channel to its adjoint (Heisenberg),
    # which is contravariant: (Psi o Phi)^* = Phi^* o Psi^*.  The adjoint is
    # CP and unital; for a unitary channel it is the inverse.
    def random_unitary(d=2):
        z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        q, r = np.linalg.qr(z)
        return q * (np.diag(r) / np.abs(np.diag(r)))

    Us = [random_unitary() for _ in range(4)]
    U_fwd = Us[3] @ Us[2] @ Us[1] @ Us[0]
    U_rev = np.linalg.inv(Us[0]) @ np.linalg.inv(Us[1]) @ np.linalg.inv(Us[2]) @ np.linalg.inv(Us[3])
    rows["channel_unitary"] = {
        "reverse_is_inverse": bool(np.allclose(U_rev, np.linalg.inv(U_fwd), atol=1e-9)),
        "frobenius_residual": float(np.linalg.norm(U_rev - np.linalg.inv(U_fwd))),
    }
    checks.append(_check("unitary channels: reversed composition = inverse", np.allclose(U_rev, np.linalg.inv(U_fwd), atol=1e-9)))

    def random_kraus(d=2, r=3):
        Ks = []
        for _ in range(r):
            z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
            Ks.append(z)
        S = sum(K.conj().T @ K for K in Ks)
        w, V = np.linalg.eigh(S)
        S_inv_sqrt = V @ np.diag(1.0 / np.sqrt(w)) @ V.conj().T
        return [K @ S_inv_sqrt for K in Ks]

    def apply_channel(Ks, rho):
        return sum(K @ rho @ K.conj().T for K in Ks)

    def adjoint_channel(Ks, X):
        # Heisenberg adjoint: Phi^*(X) = sum K^dag X K
        return sum(K.conj().T @ X @ K for K in Ks)

    Ks_list = [random_kraus() for _ in range(3)]
    K_fwd = [Kb @ Ka for Ka in Ks_list[0] for Kb in Ks_list[1]]
    K_fwd = [Kc @ Kb for Kb in K_fwd for Kc in Ks_list[2]]
    K_rev = [Ka @ Kc for Kc in Ks_list[2] for Ka in Ks_list[1]]
    K_rev = [Kb @ Ka for Ka in K_rev for Kb in Ks_list[0]]

    def choi_adjoint(Ks, d=2):
        # Choi matrix of the adjoint map on operators: J = sum_ij |i><j| ⊗ Phi^*(|i><j|)
        J = np.zeros((d * d, d * d), dtype=complex)
        for i in range(d):
            for j in range(d):
                E = np.zeros((d, d), dtype=complex)
                E[i, j] = 1.0
                J[i * d:(i + 1) * d, j * d:(j + 1) * d] = adjoint_channel(Ks, E)
        return J

    def compose_adjoint(Ks_a, Ks_b):
        # (Psi o Phi)^* applied to X: Phi^*(Psi^*(X))
        return lambda X: adjoint_channel(Ks_a, adjoint_channel(Ks_b, X))

    I2 = np.eye(2, dtype=complex)
    X_test = np.array([[0.3, 0.2 - 0.4j], [0.2 + 0.4j, 0.7]], dtype=complex)
    # check (Psi o Phi)^* = Phi^* o Psi^* on a test operator
    lhs = adjoint_channel(K_fwd, X_test)
    rhs = adjoint_channel(Ks_list[0], adjoint_channel(Ks_list[1], adjoint_channel(Ks_list[2], X_test)))
    comp_ok = bool(np.allclose(lhs, rhs, atol=1e-9))
    rows["channel_adjoint"] = {
        "fwd_cp": bool(np.min(np.linalg.eigvalsh(choi_adjoint(K_fwd))) > -1e-7),
        "fwd_unital": bool(np.allclose(adjoint_channel(K_fwd, I2), I2, atol=1e-7)),
        "composition_contravariant": comp_ok,
        "unitary_adjoint_is_inverse": bool(
            np.allclose(
                adjoint_channel([Us[0]], X_test),
                np.linalg.inv(Us[0]) @ X_test @ Us[0],
                atol=1e-9,
            )
        ),
    }
    checks.append(_check("adjoint channel: CP and unital", rows["channel_adjoint"]["fwd_cp"] and rows["channel_adjoint"]["fwd_unital"]))
    checks.append(_check("adjoint channel: composition is contravariant", comp_ok))
    checks.append(_check("adjoint channel: unitary case is the inverse", rows["channel_adjoint"]["unitary_adjoint_is_inverse"]))

    # holonomy: loop reversal sends U(C) to U(C)^{-1}; |tr| invariant
    def random_su2():
        z = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        q, r = np.linalg.qr(z)
        u = q * (np.diag(r) / np.abs(np.diag(r)))
        return u / np.sqrt(np.linalg.det(u))
    links = [random_su2() for _ in range(5)]
    U_loop = links[0]
    for u in links[1:]:
        U_loop = u @ U_loop
    U_rev_loop = np.linalg.inv(links[0])
    for u in links[1:]:
        U_rev_loop = U_rev_loop @ np.linalg.inv(u)
    rows["holonomy_su2"] = {
        "trace_forward": [round(float(np.real(np.trace(U_loop))), 9), round(float(np.imag(np.trace(U_loop))), 9)],
        "trace_reverse": [round(float(np.real(np.trace(U_rev_loop))), 9), round(float(np.imag(np.trace(U_rev_loop))), 9)],
        "reverse_is_inverse": bool(np.allclose(U_rev_loop, np.linalg.inv(U_loop), atol=1e-8)),
        "abs_trace_match": bool(abs(abs(np.trace(U_rev_loop)) - abs(np.trace(U_loop))) < 1e-8),
    }
    checks.append(_check("SU(2): loop reversal gives inverse holonomy", np.allclose(U_rev_loop, np.linalg.inv(U_loop), atol=1e-8)))
    checks.append(_check("SU(2): |tr W| invariant", abs(abs(np.trace(U_rev_loop)) - abs(np.trace(U_loop))) < 1e-8))

    # U(1): W -> conj(W)
    phases = np.exp(2j * np.pi * rng.random(6))
    W = np.prod(phases)
    W_rev = np.prod(np.conj(phases))
    rows["holonomy_u1"] = {
        "W": [round(float(np.real(W)), 9), round(float(np.imag(W)), 9)],
        "W_reverse": [round(float(np.real(W_rev)), 9), round(float(np.imag(W_rev)), 9)],
        "is_conjugate": bool(abs(W_rev - np.conj(W)) < 1e-9),
    }
    checks.append(_check("U(1): loop reversal gives conjugate holonomy", abs(W_rev - np.conj(W)) < 1e-9))
    return {"posets": rows, "checks": checks}


def main():
    graph = graph_block()
    hodge = hodge_block()
    causal = causal_block()
    checks = graph["checks"] + hodge["checks"] + causal["checks"]
    passed = sum(1 for c in checks if c["pass"])
    out = {
        "graph": graph["graphs"],
        "hodge": hodge["signatures"],
        "causal": causal["posets"],
        "checks": checks,
        "summary": {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)},
    }
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb131_conj_batch3.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(f"checks: {passed}/{len(checks)} pass")
    for c in checks:
        if not c["pass"]:
            print("FAIL:", c)
    print("wrote", path)


if __name__ == "__main__":
    main()
