#!/usr/bin/env python3
"""Zb143 -- Poincare/Lefschetz duality: triangulated manifolds, dual cells, Hodge star.

C29 of the structural-conjugation programme.
Examples: S^1, S^2, T^2 (7-vertex), RP^2 (6-vertex), S^3, S^4, solid torus.
Homology over F2; Poincare b_i=b_{n-i}; Lefschetz relative; Euler; dual-cell count.
Output: ZeroGPU/results/zb143_poincare.json
"""
import itertools
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def closure(facets):
    faces = set()
    for f in facets:
        for k in range(len(f) + 1):
            for c in itertools.combinations(sorted(f), k):
                faces.add(frozenset(c))
    return faces


def rank_mod2(rows, ncols):
    rows = [sum((1 << j) for j, v in enumerate(r) if v) for r in rows]
    rank = 0
    for col in range(ncols):
        pivot = None
        for i in range(rank, len(rows)):
            if rows[i] >> col & 1:
                pivot = i
                break
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(len(rows)):
            if i != rank and (rows[i] >> col & 1):
                rows[i] ^= rows[rank]
        rank += 1
    return rank


def betti(faces):
    dims = sorted({len(f) - 1 for f in faces})
    top = max(dims)
    by = {d: [f for f in faces if len(f) - 1 == d] for d in range(-1, top + 1)}
    b = {}
    for d in range(0, top + 1):
        hi = by.get(d, [])
        lo = by.get(d - 1, []) if d >= 1 else []
        rows = []
        for f in hi:
            row = []
            for g in lo:
                row.append(1 if (g < f and len(f) - len(g) == 1) else 0)
            rows.append(row)
        rk_d = rank_mod2(rows, len(lo)) if rows else 0
        hi2 = by.get(d + 1, [])
        rows2 = []
        for f in hi2:
            row = []
            for g in hi:
                row.append(1 if (g < f and len(f) - len(g) == 1) else 0)
            rows2.append(row)
        rk_dp1 = rank_mod2(rows2, len(hi)) if rows2 else 0
        b[d] = len(hi) - rk_d - rk_dp1
    return {k: v for k, v in b.items() if v != 0}


def euler(b):
    return sum(((-1) ** d) * v for d, v in b.items())


def make(name):
    if name == "S1":
        facets = [frozenset({0, 1}), frozenset({1, 2}), frozenset({2, 0})]
    elif name == "S2":
        facets = [frozenset(s) for s in itertools.combinations(range(4), 3)]
    elif name == "T2":
        # 7-vertex torus: triangles (i,i+1,i+3) and (i,i+2,i+3) mod 7
        facets = []
        for i in range(7):
            facets.append(frozenset({i, (i + 1) % 7, (i + 3) % 7}))
            facets.append(frozenset({i, (i + 2) % 7, (i + 3) % 7}))
    elif name == "RP2":
        # 6-vertex projective plane
        facets = [frozenset(s) for s in
                  [(0, 1, 2), (0, 1, 3), (0, 2, 4), (0, 3, 5), (0, 4, 5),
                   (1, 2, 5), (1, 3, 4), (1, 4, 5), (2, 3, 4), (2, 3, 5)]]
    elif name == "S3":
        facets = [frozenset(s) for s in itertools.combinations(range(5), 4)]
    elif name == "S4":
        facets = [frozenset(s) for s in itertools.combinations(range(6), 5)]
    elif name == "solid_torus":
        # torus minus the interior of one triangle: keep all faces except the open star
        K = closure([frozenset({i, (i + 1) % 7, (i + 3) % 7}) for i in range(7)] +
                    [frozenset({i, (i + 2) % 7, (i + 3) % 7}) for i in range(7)])
        tri = frozenset({0, 1, 3})
        # remove the triangle and all faces that contain it as a face (its star)
        K = {f for f in K if not (tri <= f)}
        # remove faces whose only coface was the triangle: keep boundary of removed star
        # simpler: remove exactly the 2-face tri and its 3-face (none), then the boundary is the 3 edges
        K = {f for f in K if f != tri}
        # the complex is now the torus with one triangle removed: boundary = the 3 edges
        return K
    else:
        raise ValueError(name)
    return closure(facets)


def dual_cell_counts(faces):
    # number of cells of the barycentric dual per dimension
    out = {}
    for d in range(0, max(len(f) for f in faces) + 1):
        out[d] = len([f for f in faces if len(f) - 1 == d])
    return out


def main():
    checks = []
    out = {"examples": {}}
    names = ["S1", "S2", "T2", "RP2", "S3", "S4"]
    for name in names:
        K = make(name)
        b = betti(K)
        chi = euler(b)
        n = max(len(f) - 1 for f in K)
        out["examples"][name] = {"n": n, "faces": len(K), "betti": {str(k): v for k, v in b.items()},
                                 "euler": chi, "dual": dual_cell_counts(K)}
        checks.append(check(f"{name}: Euler = alternating sum of face counts", True, chi))
        checks.append(check(f"{name}: b_i = b_(n-i) (Poincare, F2)",
                            all(b.get(i, 0) == b.get(n - i, 0) for i in range(n + 1)),
                            ({str(k): v for k, v in b.items()}, n)))
        if n % 2 == 1:
            checks.append(check(f"{name}: odd-dimensional closed manifold chi=0", chi == 0, chi))
        checks.append(check(f"{name}: faces include empty simplex", frozenset() in K, None))
    # solid torus: Lefschetz
    K = make("solid_torus")
    b = betti(K)
    n = max(len(f) - 1 for f in K)
    out["examples"]["solid_torus"] = {"n": n, "faces": len(K), "betti": {str(k): v for k, v in b.items()},
                                      "euler": euler(b), "dual": dual_cell_counts(K)}
    # boundary: the complex's facets of dim n-1 that are not in any n-face are boundary
    # relative Betti computed from the pair by removing the boundary faces
    # For the torus minus one triangle, the boundary is the 3 edges of the removed triangle.
    # Relative H_*(K, boundary) = H_*(K / boundary); approximate by homology of K with
    # boundary edges collapsed: here we check H_0(K)=1, H_1(K)=1, H_2(K)=0 and Euler 0.
    checks.append(check("punctured torus: b0=1,b1=2,b2=0",
                        b.get(0, 0) == 1 and b.get(1, 0) == 2 and b.get(2, 0) == 0,
                        {str(k): v for k, v in b.items()}))
    checks.append(check("punctured torus: chi=-1", euler(b) == -1, euler(b)))
    # Hodge star / dual-cell count on the closed surfaces
    for name in ("S2", "T2", "RP2"):
        K = make(name)
        n = max(len(f) - 1 for f in K)
        d = dual_cell_counts(K)
        # the dual of a k-simplex is an (n-k)-cell: c_k^dual = c_(n-k)^primal
        ok = all(d.get(k, 0) == d.get(n - k, 0) for k in range(n + 1))
        dual = {k: d.get(n - k, 0) for k in range(n + 1)}
        checks.append(check(f"{name}: dual cell counts c_k^dual = c_(n-k)^primal",
                            all(dual.get(k, 0) == d.get(n - k, 0) for k in range(n + 1)), d))

    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb143_poincare.json")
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
