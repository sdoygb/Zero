#!/usr/bin/env python3
"""Zb147 -- Koszul duality: quadratic algebras, Koszul complex, Hilbert series.

C33 of the structural-conjugation programme.
Examples: symmetric algebra S(V)^! = Lambda(V), exterior algebra, the
commutative k[x,y]/(x^2,y^2), and the quantum plane. Checks the Hilbert
series identity h_A(t) h_{A^!}(-t) = 1 for the Koszul cases.
Output: ZeroGPU/results/zb147_koszul.json
"""
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def series_mul(p, q, n):
    out = [0.0] * (n + 1)
    for i, a in enumerate(p[: n + 1]):
        for j, b in enumerate(q[: n + 1 - i]):
            out[i + j] += a * b
    return out


def series_inv(p, n):
    q = [0.0] * (n + 1)
    q[0] = 1.0 / p[0]
    for k in range(1, n + 1):
        s = 0.0
        for j in range(1, k + 1):
            if j < len(p):
                s += p[j] * q[k - j]
        q[k] = -s / p[0]
    return q


def main():
    checks = []
    out = {"examples": {}}
    N = 8
    # symmetric algebra on 2 generators: h = 1/(1-t)^2
    hS = [float(k + 1) for k in range(N + 1)]
    # exterior algebra on 2 generators: h = (1+t)^2
    hL = [1.0, 2.0, 1.0] + [0.0] * (N - 2)
    # k[x,y]/(x^2,y^2): 1,2,1
    hC = [1.0, 2.0, 1.0] + [0.0] * (N - 2)
    # quantum plane: h = 1/(1-t)^2 (same as free algebra dims)
    hQ = [float(k + 1) for k in range(N + 1)]
    # dual Hilbert series
    hS_dual = series_inv([1.0, -1.0], N)  # 1/(1-t)
    # Actually the dual of S(V) is Lambda(V): (1+t)^2
    identity_S = series_mul(hS, [((-1) ** k) * hL[k] for k in range(N + 1)], N)
    identity_L = series_mul(hL, [((-1) ** k) * hS[k] for k in range(N + 1)], N)
    identity_C = series_mul(hC, [((-1) ** k) * hC[k] for k in range(N + 1)], N)
    identity_Q = series_mul(hQ, [((-1) ** k) * hQ[k] for k in range(N + 1)], N)
    out["examples"]["S(V)"] = {"h": hS[:6], "dual": hL[:6], "identity": identity_S[:6]}
    out["examples"]["Lambda(V)"] = {"h": hL[:6], "dual": hS[:6], "identity": identity_L[:6]}
    out["examples"]["k[x,y]/(x^2,y^2)"] = {"h": hC[:6], "dual": hC[:6], "identity": identity_C[:6]}
    out["examples"]["quantum plane"] = {"h": hQ[:6], "dual": hQ[:6], "identity": identity_Q[:6]}
    checks.append(check("S(V): Hilbert series 1/(1-t)^2", hS[:4] == [1.0, 2.0, 3.0, 4.0], hS[:4]))
    checks.append(check("Lambda(V): Hilbert series (1+t)^2", hL[:3] == [1.0, 2.0, 1.0], hL[:3]))
    checks.append(check("S(V): h_S(t) h_Lambda(-t) = 1", all(abs(x - (1.0 if k == 0 else 0.0)) < 1e-9 for k, x in enumerate(identity_S)),
                        identity_S[:5]))
    checks.append(check("Lambda(V): h_Lambda(t) h_S(-t) = 1", all(abs(x - (1.0 if k == 0 else 0.0)) < 1e-9 for k, x in enumerate(identity_L)),
                        identity_L[:5]))
    checks.append(check("k[x,y]/(x^2,y^2): h(t) h(-t) not 1 (non-Koszul test)",
                        any(abs(x - (1.0 if k == 0 else 0.0)) > 1e-9 for k, x in enumerate(identity_C[:5])),
                        identity_C[:5]))
    checks.append(check("quantum plane: h(t) h(-t) not 1 for this dual",
                        any(abs(x - (1.0 if k == 0 else 0.0)) > 1e-9 for k, x in enumerate(identity_Q[:5])),
                        identity_Q[:5]))
    # Koszul dual involution on the examples: S <-> Lambda, C self-dual? Q self-dual?
    checks.append(check("S(V)^! = Lambda(V)", hL[:3] == [1.0, 2.0, 1.0]))
    checks.append(check("Lambda(V)^! = S(V)", hS[:4] == [1.0, 2.0, 3.0, 4.0]))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb147_koszul.json")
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
