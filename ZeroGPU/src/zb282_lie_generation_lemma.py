#!/usr/bin/env python3
"""Verify the Pauli-label Lie closure lemma for connected graphs containing a triangle.

Generators: iX_v (all v), iZ_u Z_v (all edges).  Bracket of two anticommuting
Pauli labels gives their F2 sum.  Expected closure: all Pauli labels commuting
with the global X flip, except 0 and the global X label.
"""
import json
import itertools

OUT = "/Users/oygb/Downloads/Zero/ZeroGPU/results/zb282_lie_generation_lemma.json"


def symp(a, b):
    x, z = a
    u, v = b
    return ((x & v).bit_count() + (z & u).bit_count()) & 1


def closure(n, edges):
    S = set()
    for i in range(n):
        S.add((1 << i, 0))
    for i, j in edges:
        S.add((0, (1 << i) | (1 << j)))
    changed = True
    while changed:
        changed = False
        L = list(S)
        for a in L:
            for b in L:
                if symp(a, b):
                    c = (a[0] ^ b[0], a[1] ^ b[1])
                    if c != (0, 0) and c not in S:
                        S.add(c)
                        changed = True
    return S


def expected(n):
    a = 1 << (n - 1)
    # Pauli strings commuting with global X: even z-weight, count 2*a^2;
    # exclude identity and global X.
    return 2 * a * a - 2


def check(name, n, edges):
    S = closure(n, edges)
    exp = expected(n)
    assert len(S) == exp, (name, len(S), exp)
    # verify all labels have even z-weight and neither 0 nor global X
    for x, z in S:
        assert z.bit_count() % 2 == 0
        assert not (x == 0 and z == 0)
        assert not (x == (1 << n) - 1 and z == 0)
    return {"name": name, "n": n, "edges": edges, "closure_size": len(S), "expected": exp}


def main():
    cases = [
        ("triangle", 3, [(0, 1), (0, 2), (1, 2)]),
        ("triangle+leaf", 4, [(0, 1), (0, 2), (1, 2), (0, 3)]),
        ("triangle+path2", 5, [(0, 1), (0, 2), (1, 2), (0, 3), (3, 4)]),
        ("triangle+K3_tail", 5, [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (3, 4)]),
    ]
    out = {"cases": [], "passed": True}
    for name, n, edges in cases:
        out["cases"].append(check(name, n, edges))
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("PASS", [(c["name"], c["closure_size"], c["expected"]) for c in out["cases"]])


if __name__ == "__main__":
    main()
