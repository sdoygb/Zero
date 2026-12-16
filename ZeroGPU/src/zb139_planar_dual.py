#!/usr/bin/env python3
"""Zb139 -- planar graph duality: Tutte polynomial, spanning-tree equality, cycle-cut.

C25 of the structural-conjugation programme.
Plane graphs: C4, K4, cube Q3, octahedron O.
Checks: T_G(x,y)=T_{G^*}(y,x); tau(G)=tau(G^*); cycle space of G = cut space of G^*.
Output: ZeroGPU/results/zb139_planar_dual.json
"""
import itertools
import json
import os
from functools import lru_cache

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


# ---------- multigraph utilities ----------
def components(V, edges):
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

    for (a, b) in edges:
        if a != b:
            union(a, b)
    return len({find(v) for v in V})


def is_loop(e):
    return e[0] == e[1]


def contract_edge(V, edges, e, label):
    u, v = e
    new = list(edges)
    new.remove(e)          # remove ONE occurrence (multigraph)
    out = []
    for (a, b) in new:
        a2 = label if a in (u, v) else a
        b2 = label if b in (u, v) else b
        out.append((a2, b2))
    V2 = [x for x in V if x not in (u, v)] + [label]
    return tuple(sorted(V2)), tuple(sorted(out))


def delete_edge(V, edges, e):
    lst = list(edges)
    lst.remove(e)          # remove ONE occurrence (multigraph)
    return tuple(sorted(V)), tuple(sorted(lst))


def poly_add(p, q):
    out = dict(p)
    for k, v in q:
        out[k] = out.get(k, 0) + v
        if out[k] == 0:
            del out[k]
    return tuple(sorted(out.items()))


def poly_shift(p, di, dj):
    return tuple(sorted(((i + di, j + dj), c) for (i, j), c in p))


@lru_cache(maxsize=None)
def tutte(V, edges):
    """Full Tutte polynomial as ((i,j),coeff) sorted."""
    if not edges:
        return (((0, 0), 1),)
    e = edges[0]
    if is_loop(e):
        return poly_shift(tutte(*delete_edge(V, edges, e)), 0, 1)
    # bridge? (remove ONE occurrence)
    em = list(edges)
    em.remove(e)
    if components(V, edges) < components(V, em):
        lab = min(e[0], e[1])
        return poly_shift(tutte(*contract_edge(V, edges, e, lab)), 1, 0)
    return poly_add(tutte(*delete_edge(V, edges, e)),
                    tutte(*contract_edge(V, edges, e, min(e[0], e[1]))))


def tutte_eval(poly, x, y):
    return sum(c * (x ** i) * (y ** j) for (i, j), c in poly)


def tutte_dual_check(poly, poly_dual):
    d = dict(poly)
    dd = dict(poly_dual)
    for (i, j), c in d.items():
        if dd.get((j, i), 0) != c:
            return False
    return set((j, i) for (i, j) in d) == set(dd.keys())


def spanning_tree_count(V, edges):
    """Matrix-Tree for multigraph."""
    V = list(V)
    idx = {v: i for i, v in enumerate(V)}
    n = len(V)
    L = np.zeros((n, n))
    for (a, b) in edges:
        if a == b:
            continue
        i, j = idx[a], idx[b]
        L[i, i] += 1
        L[j, j] += 1
        L[i, j] -= 1
        L[j, i] -= 1
    if n == 1:
        return 1
    return int(round(np.linalg.det(L[1:, 1:])))


def is_spanning_tree(V, edges):
    V = list(V)
    if len(edges) != len(V) - 1:
        return False
    return components(V, edges) == 1


def spanning_trees(V, edges):
    V = list(V)
    return [tuple(c) for c in itertools.combinations(sorted(edges), len(V) - 1)
            if components(V, c) == 1]


# ---------- plane graphs (dual via edge-face incidence) ----------
def build_plane(name):
    if name == "C4":
        V = tuple(range(4))
        edges = tuple(sorted([(0, 1), (1, 2), (2, 3), (3, 0)]))
        faces = [("F0", [0, 1, 2, 3]), ("F1", [3, 2, 1, 0])]
        # edge -> (face_a, face_b)
        ef = {((0, 1)): ("F0", "F1"), ((1, 2)): ("F0", "F1"),
              ((2, 3)): ("F0", "F1"), ((3, 0)): ("F0", "F1")}
        ef = {tuple(sorted(k)): v for k, v in ef.items()}
    elif name == "K4":
        V = tuple(range(4))
        edges = tuple(sorted([(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]))
        faces = [("F0", [0, 1, 2]), ("F1", [0, 1, 3]), ("F2", [1, 2, 3]), ("F3", [2, 0, 3])]
        ef = {((0, 1)): ("F0", "F1"), ((1, 2)): ("F0", "F2"), ((0, 2)): ("F0", "F3"),
              ((0, 3)): ("F1", "F3"), ((1, 3)): ("F1", "F2"), ((2, 3)): ("F2", "F3")}
        ef = {tuple(sorted(k)): v for k, v in ef.items()}
    elif name == "Q3":
        V = tuple(range(8))
        edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
                 (0, 4), (1, 5), (2, 6), (3, 7)]
        edges = tuple(sorted(edges))
        faces = [("B", [0, 1, 2, 3]), ("T", [4, 5, 6, 7]), ("Fr", [0, 1, 5, 4]),
                 ("R", [1, 2, 6, 5]), ("Ba", [2, 3, 7, 6]), ("L", [3, 0, 4, 7])]
        pair = {(0, 1): ("B", "Fr"), (1, 2): ("B", "R"), (2, 3): ("B", "Ba"), (3, 0): ("B", "L"),
                (4, 5): ("T", "Fr"), (5, 6): ("T", "R"), (6, 7): ("T", "Ba"), (7, 4): ("T", "L"),
                (0, 4): ("Fr", "L"), (1, 5): ("Fr", "R"), (2, 6): ("R", "Ba"), (3, 7): ("Ba", "L")}
        ef = {tuple(sorted(k)): v for k, v in pair.items()}
    elif name == "O":
        # octahedron: 0=B,1=Fr,2=R,3=Ba,4=L,5=T; 8 triangular faces
        V = tuple(range(6))
        edges = tuple(sorted([(0, 1), (0, 2), (0, 3), (0, 4),
                              (5, 1), (5, 2), (5, 3), (5, 4),
                              (1, 4), (1, 2), (2, 3), (3, 4)]))
        faces = [("f0", [0, 1, 2]), ("f1", [0, 2, 3]), ("f2", [0, 3, 4]), ("f3", [0, 4, 1]),
                 ("f4", [5, 1, 2]), ("f5", [5, 2, 3]), ("f6", [5, 3, 4]), ("f7", [5, 4, 1])]
        p = {(0, 1): ("f0", "f3"), (0, 2): ("f0", "f1"), (0, 3): ("f1", "f2"), (0, 4): ("f2", "f3"),
             (5, 1): ("f4", "f7"), (5, 2): ("f4", "f5"), (5, 3): ("f5", "f6"), (5, 4): ("f6", "f7"),
             (1, 4): ("f3", "f7"), (1, 2): ("f0", "f4"), (2, 3): ("f1", "f5"), (3, 4): ("f2", "f6")}
        ef = {tuple(sorted(k)): v for k, v in p.items()}
    else:
        raise ValueError(name)
    return V, edges, faces, ef


def dual_graph(V, edges, faces, ef):
    dual_V = tuple(f[0] for f in faces)
    dual_edges = []
    for e in edges:
        a, b = ef[tuple(sorted(e))]
        dual_edges.append(tuple(sorted((a, b))))
    return tuple(sorted(dual_V)), tuple(sorted(dual_edges))


def main():
    checks = []
    out = {"graphs": {}}
    for name in ("C4", "K4", "Q3", "O"):
        V, edges, faces, ef = build_plane(name)
        dual_V, dual_edges = dual_graph(V, edges, faces, ef)
        poly = tutte(tuple(sorted(V)), edges)
        poly_d = tutte(tuple(sorted(dual_V)), dual_edges)
        tau = spanning_tree_count(V, edges)
        taux = spanning_tree_count(dual_V, dual_edges)
        tau_tutte = tutte_eval(poly, 1, 1)
        tau_tutte_d = tutte_eval(poly_d, 1, 1)
        dcheck = tutte_dual_check(poly, poly_d)
        cyc_G = len(edges) - len(V) + components(V, edges)
        cut_G = len(V) - components(V, edges)
        cyc_d = len(dual_edges) - len(dual_V) + components(dual_V, dual_edges)
        cut_d = len(dual_V) - components(dual_V, dual_edges)
        out["graphs"][name] = {
            "V": len(V), "E": len(edges), "F": len(faces),
            "dual_V": len(dual_V), "dual_E": len(dual_edges),
            "tau": int(tau), "tau_dual": int(taux),
            "tau_tutte": int(round(tau_tutte)), "tau_tutte_dual": int(round(tau_tutte_d)),
            "tutte_terms": len(poly), "dual_tutte_terms": len(poly_d),
            "tutte_dual": bool(dcheck),
            "cycle_G": int(cyc_G), "cut_G": int(cut_G),
            "cycle_dual": int(cyc_d), "cut_dual": int(cut_d),
            "cycle_equals_cut_dual": bool(cyc_G == cut_d),
            "cut_equals_cycle_dual": bool(cut_G == cyc_d),
            "tutte_at_1_1": int(round(tutte_eval(poly, 1, 1))),
            "tutte_at_2_1": int(round(tutte_eval(poly, 2, 1))),
            "tutte_at_1_2": int(round(tutte_eval(poly, 1, 2))),
            "tutte_at_2_2": int(round(tutte_eval(poly, 2, 2))),
        }
        checks.append(check(f"{name}: dual edge count = primal", len(dual_edges) == len(edges),
                            [len(edges), len(dual_edges)]))
        checks.append(check(f"{name}: Tutte duality T_G(x,y)=T_dual(y,x)", dcheck))
        checks.append(check(f"{name}: tau(G)=tau(G*)", tau == taux, [int(tau), int(taux)]))
        checks.append(check(f"{name}: tau = T(1,1)", tau == round(tau_tutte), [int(tau), tau_tutte]))
        checks.append(check(f"{name}: cycle(G)=cut(G*)", cyc_G == cut_d, [int(cyc_G), int(cut_d)]))
        checks.append(check(f"{name}: cut(G)=cycle(G*)", cut_G == cyc_d, [int(cut_G), int(cyc_d)]))
        # spanning-tree complement bijection
        st = spanning_trees(V, edges)
        st_set = set(tuple(sorted(tuple(sorted(e)) for e in T)) for T in st)
        all_edges = set(tuple(sorted(e)) for e in edges)
        comp_ok = True
        dual_edge_of = {tuple(sorted(e)): tuple(sorted(ef[tuple(sorted(e))])) for e in edges}
        for T in st_set:
            comp = tuple(sorted(dual_edge_of[e] for e in (all_edges - set(T))))
            if len(comp) != len(dual_V) - 1 or components(dual_V, comp) != 1:
                comp_ok = False
                break
        checks.append(check(f"{name}: complement of spanning tree is dual spanning tree",
                            comp_ok, len(st)))
        checks.append(check(f"{name}: spanning-tree count = T(1,1) (Matrix-Tree)",
                            tau == round(tau_tutte), [int(tau), tau_tutte]))
    # C4 explicit polynomial
    V, edges, faces, ef = build_plane("C4")
    poly = dict(tutte(tuple(sorted(V)), edges))
    out["C4_tutte"] = {"%d,%d" % k: int(v) for k, v in poly.items()}
    checks.append(check("C4: T = x^3+x^2+x+y",
                        poly == {(3, 0): 1, (2, 0): 1, (1, 0): 1, (0, 1): 1}, {"%d,%d" % k: v for k, v in poly.items()}))
    V, edges, faces, ef = build_plane("K4")
    poly = dict(tutte(tuple(sorted(V)), edges))
    out["K4_tutte"] = {"%d,%d" % k: int(v) for k, v in poly.items()}
    expected = {(3, 0): 1, (2, 0): 3, (1, 0): 2, (1, 1): 4, (0, 1): 2, (0, 2): 3, (0, 3): 1}
    checks.append(check("K4: T = x^3+3x^2+2x+4xy+2y+3y^2+y^3", poly == expected, {"%d,%d" % k: v for k, v in poly.items()}))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb139_planar_dual.json")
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
