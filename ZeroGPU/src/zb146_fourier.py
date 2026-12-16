#!/usr/bin/env python3
"""Zb146 -- non-abelian Fourier: Peter-Weyl, Plancherel, Frobenius-Schur types.

C32 of the structural-conjugation programme.
Groups: S3, D4, Q8, A4, V4. Character tables hard-coded from the standard
tables; orthogonality, sum of squares, FS indicator, regular decomposition.
Output: ZeroGPU/results/zb146_fourier.json
"""
import json
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


# group data: order, class sizes, class names, character table rows, square-class map
GROUPS = {
    "S3": {
        "order": 6,
        "sizes": [1, 3, 2],
        "classes": ["1", "(12)", "(123)"],
        "chi": [[1, 1, 1], [1, -1, 1], [2, 0, -1]],
        "square": [0, 0, 2],  # class of g^2 per class
        "dims": [1, 1, 2],
    },
    "D4": {
        "order": 8,
        "sizes": [1, 1, 2, 2, 2],
        "classes": ["1", "r2", "r", "s", "sr"],
        "chi": [[1, 1, 1, 1, 1], [1, 1, 1, -1, -1], [1, 1, -1, 1, -1],
                [1, 1, -1, -1, 1], [2, -2, 0, 0, 0]],
        "square": [0, 0, 1, 0, 0],
        "dims": [1, 1, 1, 1, 2],
    },
    "Q8": {
        "order": 8,
        "sizes": [1, 1, 2, 2, 2],
        "classes": ["1", "-1", "i", "j", "k"],
        "chi": [[1, 1, 1, 1, 1], [1, 1, 1, -1, -1], [1, 1, -1, 1, -1],
                [1, 1, -1, -1, 1], [2, -2, 0, 0, 0]],
        "square": [0, 0, 1, 1, 1],
        "dims": [1, 1, 1, 1, 2],
    },
    "A4": {
        "order": 12,
        "sizes": [1, 3, 4, 4],
        "classes": ["1", "(12)(34)", "(123)", "(132)"],
        "chi": [[1, 1, 1, 1], [1, 1, -0.5 + 0.8660254037844386j, -0.5 - 0.8660254037844386j],
                [1, 1, -0.5 - 0.8660254037844386j, -0.5 + 0.8660254037844386j], [3, -1, 0, 0]],
        "square": [0, 0, 3, 2],
        "dims": [1, 1, 1, 3],
    },
    "V4": {
        "order": 4,
        "sizes": [1, 1, 1, 1],
        "classes": ["1", "a", "b", "ab"],
        "chi": [[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]],
        "square": [0, 0, 0, 0],
        "dims": [1, 1, 1, 1],
    },
}


def inner_product(chi1, chi2, sizes, order):
    return sum(s * c1 * np.conj(c2) for s, c1, c2 in zip(sizes, chi1, chi2)) / order


def fs_indicator(chi, sizes, square, order):
    return sum(s * chi[sq] for s, sq in zip(sizes, square)) / order


def main():
    checks = []
    out = {"groups": {}}
    for name, G in GROUPS.items():
        order = G["order"]
        sizes = G["sizes"]
        chi = [np.array(row, dtype=complex) for row in G["chi"]]
        dims = G["dims"]
        rec = {"order": order, "classes": G["classes"], "sizes": sizes,
               "chi": [[complex(x) for x in row] for row in G["chi"]],
               "dims": dims}
        # orthonormality
        orth = all(abs(inner_product(chi[i], chi[j], sizes, order) - (1 if i == j else 0)) < 1e-9
                   for i in range(len(chi)) for j in range(len(chi)))
        checks.append(check(f"{name}: character orthonormality", orth))
        # sum of squares
        sq = sum(d * d for d in dims)
        checks.append(check(f"{name}: sum d^2 = |G|", sq == order, (sq, order)))
        # FS indicator
        fs = [fs_indicator(c, sizes, G["square"], order) for c in chi]
        fs_real = [float(np.real_if_close(x)) for x in fs]
        rec["fs"] = fs_real
        checks.append(check(f"{name}: FS indicator in {{1,0,-1}}",
                            all(abs(x - round(x)) < 1e-9 and round(x) in (1, 0, -1) for x in fs_real),
                            fs_real))
        # regular representation: chi_reg = sum d_rho chi_rho
        reg = np.zeros(len(sizes), dtype=complex)
        for d, c in zip(dims, chi):
            reg += d * c
        expected = np.array([order] + [0] * (len(sizes) - 1), dtype=complex)
        checks.append(check(f"{name}: regular character = sum d chi", np.allclose(reg, expected), reg.tolist()))
        # Plancherel for a test class function f = delta_e (or a simple function)
        f = np.zeros(len(sizes), dtype=complex)
        f[0] = 1.0
        # Fourier: hat f(rho) = sum_g f(g) rho(g); only class function -> scalar multiple of identity
        # For delta_e, hat f(rho) = sum_c |C| f_C chi_rho(C) = chi_rho(1)
        hat_vals = [sum(sizes[k] * f[k] * c[k] for k in range(len(sizes))) for c in chi]
        rec["hat_delta_e"] = [complex(x) for x in hat_vals]
        checks.append(check(f"{name}: Fourier of delta_e = chi(1)", all(abs(hat_vals[i] - dims[i]) < 1e-9 for i in range(len(dims))),
                            hat_vals))
        # Plancherel: sum_g |f(g)|^2 = (1/|G|) sum_rho d_rho ||hat f(rho)||^2
        lhs = sum(s * abs(f[k]) ** 2 for k, s in enumerate(sizes))
        rhs = sum(abs(h) ** 2 for h in hat_vals) / order
        checks.append(check(f"{name}: Plancherel for delta_e", abs(lhs - rhs) < 1e-9, (lhs, rhs)))
        # real/complex/quaternionic summary
        types = []
        for x in fs_real:
            types.append("real" if abs(x - 1) < 1e-9 else ("complex" if abs(x) < 1e-9 else "quaternionic"))
        rec["types"] = types
        out["groups"][name] = rec
    # abelian check: V4 all dims 1
    checks.append(check("V4: abelian (all irreps 1-dim)", all(d == 1 for d in GROUPS["V4"]["dims"])))
    checks.append(check("S3: non-abelian (has 2-dim)", 2 in GROUPS["S3"]["dims"]))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb146_fourier.json")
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
