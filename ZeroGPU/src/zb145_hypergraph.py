#!/usr/bin/env python3
"""Zb145 -- hypergraph duality: edge-vertex transpose, incidence dual, degree/size exchange.

C31 of the structural-conjugation programme.
Examples: Fano plane (self-dual), star, path, complete 3-uniform K5^3.
Checks: H**=H; B(H*)=B(H)^T; degree/size exchange; Fano self-dual; Potts random cluster.
Output: ZeroGPU/results/zb145_hypergraph.json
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


def dual(V, E):
    # H* = (E, {E_v : v in V}) where E_v = {e in E : v in e}
    dV = tuple(range(len(E)))
    dE = []
    for v in V:
        dE.append(frozenset(i for i, e in enumerate(E) if v in e))
    return dV, tuple(dE)


def incidence(V, E):
    idx_v = {v: i for i, v in enumerate(V)}
    idx_e = {e: j for j, e in enumerate(E)}
    B = [[0] * len(E) for _ in V]
    for j, e in enumerate(E):
        for v in e:
            B[idx_v[v]][j] = 1
    return B


def matrix_transpose(B):
    return [[B[i][j] for i in range(len(B))] for j in range(len(B[0]))]


def degree_size(V, E):
    deg = {v: sum(1 for e in E if v in e) for v in V}
    size = {e: len(e) for e in E}
    return deg, size


def same_incidence_upto_iso(H1, H2):
    # quick canonical check for small examples: compare sorted degree/size multisets
    d1, s1 = degree_size(*H1)
    d2, s2 = degree_size(*H2)
    return sorted(d1.values()) == sorted(d2.values()) and sorted(s1.values()) == sorted(s2.values())


def components(V, E, A):
    parent = {v: v for v in V}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for e in A:
        verts = list(e)
        for k in range(1, len(verts)):
            union(verts[0], verts[k])
    return len({find(v) for v in V})


def potts_hyper(V, E, q, v):
    s = 0.0
    for k in range(len(E) + 1):
        for A in itertools.combinations(E, k):
            s += (q ** components(V, E, A)) * (v ** k)
    return s


def make(name):
    if name == "Fano":
        V = tuple(range(7))
        E = tuple(frozenset({(i + a) % 7 for a in (0, 1, 3)}) for i in range(7))
    elif name == "star":
        V = tuple(range(4))
        E = (frozenset({0, 1}), frozenset({0, 2}), frozenset({0, 3}))
    elif name == "path":
        V = tuple(range(4))
        E = (frozenset({0, 1}), frozenset({1, 2}), frozenset({2, 3}))
    elif name == "K5_3":
        V = tuple(range(5))
        E = tuple(sorted((frozenset(c) for c in itertools.combinations(V, 3)), key=lambda s: sorted(s)))
    else:
        raise ValueError(name)
    return V, E


def main():
    checks = []
    out = {"examples": {}}
    for name in ("Fano", "star", "path", "K5_3"):
        V, E = make(name)
        dV, dE = dual(V, E)
        d2V, d2E = dual(dV, dE)
        B = incidence(V, E)
        Bd = incidence(dV, dE)
        deg, size = degree_size(V, E)
        ddeg, dsize = degree_size(dV, dE)
        rec = {
            "V": len(V), "E": len(E), "dual_V": len(dV), "dual_E": len(dE),
            "degrees": sorted(deg.values()), "sizes": sorted(size.values()),
            "dual_degrees": sorted(ddeg.values()), "dual_sizes": sorted(dsize.values()),
            "B_T": matrix_transpose(B),
        }
        out["examples"][name] = rec
        checks.append(check(f"{name}: H**=H", (d2V, d2E) == (V, E), (len(d2V), len(d2E))))
        checks.append(check(f"{name}: B(H*)=B(H)^T", Bd == matrix_transpose(B)))
        checks.append(check(f"{name}: dual degree = size", sorted(ddeg.values()) == sorted(size.values()),
                            (sorted(ddeg.values()), sorted(size.values()))))
        checks.append(check(f"{name}: dual size = degree", sorted(dsize.values()) == sorted(deg.values()),
                            (sorted(dsize.values()), sorted(deg.values()))))
        if name == "Fano":
            checks.append(check("Fano: degree 3 and size 3", all(x == 3 for x in deg.values()) and
                                all(x == 3 for x in size.values()),
                                (sorted(deg.values()), sorted(size.values()))))
            checks.append(check("Fano: self-dual (degree/size multisets)", same_incidence_upto_iso((V, E), (dV, dE))))
    # Potts random cluster on the Fano plane
    V, E = make("Fano")
    for q in (2, 3):
        for v in (0.5, 1.0):
            z = potts_hyper(V, E, q, v)
            out["examples"]["Fano"].setdefault("potts", {})[f"q={q},v={v}"] = z
            checks.append(check(f"Fano: Potts q={q} v={v} positive finite", z > 0 and z < 1e9, z))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb145_hypergraph.json")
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
