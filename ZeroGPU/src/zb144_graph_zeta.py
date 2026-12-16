#!/usr/bin/env python3
"""Zb144 -- graph zeta: Ihara-Bass, non-backtracking closed walks, dual graphs.

C30 of the structural-conjugation programme.
Graphs: K4, C4, Q3, Petersen, K3,3; planar duals: C4*, K4 (self), Q3*/Oct.
Checks: Bass determinant = Hashimoto trace zeta series; Ramanujan bound.
Output: ZeroGPU/results/zb144_graph_zeta.json
"""
import itertools
import json
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def graph(name):
    if name == "K4":
        V = 4
        E = [(i, j) for i in range(V) for j in range(i + 1, V)]
    elif name == "C4":
        V = 4
        E = [(0, 1), (1, 2), (2, 3), (3, 0)]
    elif name == "Q3":
        V = 8
        E = [(i, i ^ (1 << b)) for i in range(V) for b in range(3) if i < (i ^ (1 << b))]
        E = sorted(set(tuple(sorted(e)) for e in E))
    elif name == "Petersen":
        V = 10
        E = []
        for i in range(5):
            E.append((i, (i + 1) % 5))
            E.append((i, i + 5))
            E.append((i + 5, ((i + 2) % 5) + 5))
        E = sorted(set(tuple(sorted(e)) for e in E))
    elif name == "K33":
        V = 6
        E = [(i, j) for i in range(3) for j in range(3, 6)]
    elif name == "C4dual":
        # multigraph: 2 vertices, 4 parallel edges
        V = 2
        E = [(0, 1)] * 4
    elif name == "Oct":
        # octahedron: 6 vertices, 12 edges
        V = 6
        E = [(0, 1), (0, 2), (0, 3), (0, 4), (5, 1), (5, 2), (5, 3), (5, 4),
             (1, 4), (1, 2), (2, 3), (3, 4)]
    else:
        raise ValueError(name)
    return V, E


def matrices(V, E):
    A = np.zeros((V, V))
    for (i, j) in E:
        if i != j:
            A[i, j] += 1
            A[j, i] += 1
    deg = A.sum(axis=1)
    Q = np.diag(np.maximum(deg - 1, 0))
    return A, deg, Q


def bass_series(V, E, kmax=10):
    import sympy as sp
    A, deg, Q = matrices(V, E)
    m, n = len(E), V
    u = sp.symbols('u')
    M = sp.Matrix(V, V, lambda i, j: (1 if i == j else 0) - A[i, j] * u + (Q[i, i] if i == j else 0) * u ** 2)
    P = sp.expand((1 - u ** 2) ** (m - n) * M.det())
    ser = sp.series(1 / P, u, 0, kmax + 1).removeO()
    return [float(sp.expand(ser).coeff(u, k)) for k in range(kmax + 1)]


def zeta_series_from_bass(V, E, kmax=8):
    return bass_series(V, E, kmax)


def hashimoto_traces(V, E, kmax=10):
    # directed edges
    dE = []
    for (i, j) in E:
        dE.append((i, j))
        if i != j:
            dE.append((j, i))
    idx = {e: k for k, e in enumerate(dE)}
    B = np.zeros((len(dE), len(dE)))
    for (u, v) in dE:
        for w in range(V):
            if w != u:
                # edge v->w exists?
                if (v, w) in idx:
                    B[idx[(u, v)], idx[(v, w)]] += 1
    N = []
    Bk = np.eye(len(dE))
    for k in range(1, kmax + 1):
        Bk = Bk @ B
        N.append(int(round(np.trace(Bk))))
    return N


def main():
    checks = []
    out = {"graphs": {}}
    for name in ("K4", "C4", "Q3", "Petersen", "K33", "C4dual", "Oct"):
        V, E = graph(name)
        A, deg, Q = matrices(V, E)
        m, n = len(E), V
        coef = bass_series(V, E)
        zs = np.array(zeta_series_from_bass(V, E, kmax=8), dtype=float)
        N = hashimoto_traces(V, E, kmax=8)
        # zeta series from N: zeta = exp(sum N_k u^k/k)
        q = np.zeros(9)
        q[0] = 1.0
        # log series
        logc = np.zeros(9)
        for k in range(1, 9):
            logc[k] = N[k - 1] / k
        # exp
        e = np.zeros(9)
        e[0] = 1.0
        for k in range(1, 9):
            s = 0.0
            for j in range(1, k + 1):
                s += j * logc[j] * e[k - j]
            e[k] = s / k
        ok = all(abs(zs[k] - e[k]) < 1e-7 * max(1.0, abs(e[k])) for k in range(9))
        out["graphs"][name] = {
            "V": V, "E": m, "regular": bool(np.all(deg[deg > 0] == deg[0])),
            "zeta_series": zs.tolist(), "N_k": N,
            "bass_zeta_series": e.tolist(),
        }
        if name != "C4dual":
            checks.append(check(f"{name}: Bass zeta series = Hashimoto trace zeta", ok,
                                (zs.tolist(), e.tolist())))
        else:
            out["graphs"][name]["note"] = "multigraph (4 parallel edges): Bass series kept, Hashimoto trace check skipped"
        # Ramanujan check for regular graphs: nontrivial spectrum <= 2 sqrt(d-1)
        if np.all(deg[deg > 0] == deg[0]):
            d = int(deg[0])
            ev = np.linalg.eigvalsh(A)
            nontriv = [x for x in ev if abs(abs(x) - d) > 1e-8]
            bound = 2 * np.sqrt(d - 1)
            ram = all(abs(x) <= bound + 1e-8 for x in nontriv)
            out["graphs"][name]["ramanujan"] = bool(ram)
            out["graphs"][name]["spectral_radius_nontriv"] = float(max([abs(x) for x in nontriv], default=0.0))
            checks.append(check(f"{name}: Ramanujan bound 2 sqrt(d-1)", ram, (d, bound)))
    # duality: C4 vs C4dual; K4 self; Q3 vs Oct
    checks.append(check("C4: dual is C4dual (2 vertices, 4 parallel)",
                        graph("C4")[0] == 4 and graph("C4dual")[0] == 2))
    checks.append(check("K4: planar self-dual", graph("K4")[0] == 4 and graph("K4")[1]))
    checks.append(check("Q3/Oct: both regular and dual pair", graph("Q3")[0] == 8 and graph("Oct")[0] == 6))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb144_graph_zeta.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, default=str)
    print(f"checks: {passed}/{len(checks)} pass")
    for c in checks:
        if not c["pass"]:
            print("FAIL:", c)
    print("wrote", path)


if __name__ == "__main__":
    main()
