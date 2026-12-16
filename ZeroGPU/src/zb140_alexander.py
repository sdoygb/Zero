#!/usr/bin/env python3
"""Zb140 -- simplicial Alexander dual: reduced homology, Euler sign, Stanley-Reisner.

C26 of the structural-conjugation programme.
Complexes: 3-cycle, 4-cycle, two disjoint edges, hollow tetrahedron, two points,
full simplex (exception), empty complex.
Homology over F2; Alexander dual via minimal non-faces.
Output: ZeroGPU/results/zb140_alexander.json
"""
import itertools
import json
import os
from functools import lru_cache

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def powerset(n):
    for k in range(n + 1):
        for c in itertools.combinations(range(n), k):
            yield frozenset(c)


def closure(facets):
    faces = {frozenset()}
    for f in facets:
        for k in range(len(f) + 1):
            for c in itertools.combinations(sorted(f), k):
                faces.add(frozenset(c))
    return faces


def alexander_dual(faces, n):
    allf = set(powerset(n))
    non = allf - faces
    minimal = [F for F in non if not any(G < F for G in non)]
    dual_facets = [frozenset(set(range(n)) - F) for F in minimal]
    return closure(dual_facets)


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


def betti(faces, maxdim=None):
    if not faces or faces == {frozenset()}:
        return {-1: 1}
    dims = sorted({len(f) - 1 for f in faces})
    top = max(dims)
    if maxdim is not None:
        top = max(top, maxdim)
    by = {d: sorted([f for f in faces if len(f) - 1 == d], key=lambda x: sorted(x))
          for d in range(-1, top + 1)}
    b = {}
    for d in range(0, top + 1):
        faces_d = by.get(d, [])
        faces_dm1 = by.get(d - 1, []) if d >= 1 else [by.get(-1, [])]
        if d == 0:
            faces_dm1 = by.get(-1, [frozenset()])
        rows = []
        for f in faces_d:
            row = []
            for g in faces_dm1:
                row.append(1 if (g < f and len(f) - len(g) == 1) else 0)
            rows.append(row)
        rk_d = rank_mod2(rows, len(faces_dm1)) if rows else 0
        # boundary d+1
        faces_dp1 = by.get(d + 1, [])
        rows2 = []
        for f in faces_dp1:
            row = []
            for g in faces_d:
                row.append(1 if (g < f and len(f) - len(g) == 1) else 0)
            rows2.append(row)
        rk_dp1 = rank_mod2(rows2, len(faces_d)) if rows2 else 0
        b[d] = len(faces_d) - rk_d - rk_dp1
    return {k: v for k, v in b.items() if v != 0}


def euler_reduced(b):
    return sum(((-1) ** d) * v for d, v in b.items())


def euler_from_faces(faces):
    if not faces:
        return -1
    s = 0
    for d in range(0, max(len(f) for f in faces) + 1):
        s += ((-1) ** d) * len([f for f in faces if len(f) == d + 1])
    return s - 1


def make(name):
    if name == "cycle3":
        n = 3
        facets = [frozenset({0, 1}), frozenset({1, 2}), frozenset({0, 2})]
    elif name == "cycle4":
        n = 4
        facets = [frozenset({0, 1}), frozenset({1, 2}), frozenset({2, 3}), frozenset({3, 0})]
    elif name == "two_edges":
        n = 4
        facets = [frozenset({0, 1}), frozenset({2, 3})]
    elif name == "hollow_tetra":
        n = 4
        facets = [frozenset({0, 1, 2}), frozenset({0, 1, 3}),
                  frozenset({0, 2, 3}), frozenset({1, 2, 3})]
    elif name == "two_points":
        n = 2
        facets = [frozenset({0}), frozenset({1})]
    elif name == "full_simplex":
        n = 3
        facets = [frozenset({0, 1, 2})]
    elif name == "empty":
        n = 3
        facets = []
    else:
        raise ValueError(name)
    return n, closure(facets)


def main():
    checks = []
    out = {"examples": {}}
    names = ["cycle3", "cycle4", "two_edges", "hollow_tetra", "two_points", "full_simplex", "empty"]
    for name in names:
        n, faces = make(name)
        dual = alexander_dual(faces, n)
        b = betti(faces)
        bd = betti(dual)
        chi = euler_reduced(b)
        chid = euler_reduced(bd)
        chi_faces = euler_from_faces(faces)
        chid_faces = euler_from_faces(dual)
        rec = {
            "n": n, "faces": len(faces), "dual_faces": len(dual),
            "betti": {str(k): v for k, v in b.items()},
            "dual_betti": {str(k): v for k, v in bd.items()},
            "euler": chi, "dual_euler": chid,
            "euler_from_faces": chi_faces, "dual_euler_from_faces": chid_faces,
            "full_simplex": name == "full_simplex",
        }
        out["examples"][name] = rec
        checks.append(check(f"{name}: Euler from Betti = face count", chi == chi_faces,
                            (chi, chi_faces)))
        checks.append(check(f"{name}: dual Euler from Betti = face count", chid == chid_faces,
                            (chid, chid_faces)))
        if name != "full_simplex":
            ok = all(b.get(i, 0) == bd.get(n - i - 3, 0) for i in range(-1, n + 1))
            checks.append(check(f"{name}: Alexander duality b_i(K)=b_{{n-i-3}}(K*)", ok,
                                ({str(k): v for k, v in b.items()},
                                 {str(k): v for k, v in bd.items()})))
            checks.append(check(f"{name}: Euler chi(K)=(-1)^(n-1) chi(K*)",
                                chi == ((-1) ** (n - 1)) * chid, (chi, chid, n)))
        else:
            checks.append(check(f"{name}: full simplex is the exception (duality fails)",
                                bd.get(-1, 0) == 1 and b.get(1, 0) == 0,
                                ({str(k): v for k, v in b.items()},
                                 {str(k): v for k, v in bd.items()})))
        # dual of dual = K (for non-full, non-empty)
        if name not in ("full_simplex",):
            dd = alexander_dual(dual, n)
            checks.append(check(f"{name}: Alexander dual is an involution", dd == faces,
                                (len(dd), len(faces))))
    # explicit small checks
    checks.append(check("cycle3: b1=1, dual b-1=1",
                        out["examples"]["cycle3"]["betti"] == {"1": 1} and
                        out["examples"]["cycle3"]["dual_betti"] == {"-1": 1},
                        out["examples"]["cycle3"]))
    checks.append(check("cycle4: b1=1, dual b0=1",
                        out["examples"]["cycle4"]["betti"] == {"1": 1} and
                        out["examples"]["cycle4"]["dual_betti"] == {"0": 1},
                        out["examples"]["cycle4"]))
    checks.append(check("two_edges: b0=1, dual b1=1",
                        out["examples"]["two_edges"]["betti"] == {"0": 1} and
                        out["examples"]["two_edges"]["dual_betti"] == {"1": 1},
                        out["examples"]["two_edges"]))
    checks.append(check("hollow_tetra: b2=1, dual b-1=1",
                        out["examples"]["hollow_tetra"]["betti"] == {"2": 1} and
                        out["examples"]["hollow_tetra"]["dual_betti"] == {"-1": 1},
                        out["examples"]["hollow_tetra"]))
    checks.append(check("empty: b-1=1, dual b1=1 (boundary of 2-simplex)",
                        out["examples"]["empty"]["betti"] == {"-1": 1} and
                        out["examples"]["empty"]["dual_betti"] == {"1": 1},
                        out["examples"]["empty"]))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb140_alexander.json")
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
