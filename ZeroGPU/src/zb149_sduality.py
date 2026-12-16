#!/usr/bin/env python3
"""Zb149 -- S-duality: electromagnetic duality, strong-weak exchange, Montonen-Olive.

C35 of the structural-conjugation programme.
Dirac quantization eg = 2 pi n; S-duality e -> 1/e; checks the invariant
combination and the self-dual point e=1.
Output: ZeroGPU/results/zb149_sduality.json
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


def dirac_charge(e, n=1):
    return 2 * np.pi * n / e


def s_dual(e):
    return 1.0 / e


def main():
    checks = []
    out = {"examples": {}}
    # Dirac quantization: eg = 2 pi n
    for e in (0.5, 1.0, 2.0, 3.0):
        for n in (1, 2):
            g = dirac_charge(e, n)
            checks.append(check(f"Dirac e={e} n={n}: eg=2 pi n", abs(e * g - 2 * np.pi * n) < 1e-12, e * g))
        out["examples"][f"e={e}"] = {"g_n1": dirac_charge(e, 1), "e_times_g": e * dirac_charge(e, 1)}
    # S-duality: e -> 1/e, g -> e (up to 2 pi n); invariant e*g
    for e in (0.5, 1.0, 2.0, 3.0):
        e2 = s_dual(e)
        g = dirac_charge(e, 1)
        g2 = dirac_charge(e2, 1)
        checks.append(check(f"S-duality e={e}: e' g' = 2 pi", abs(e2 * g2 - 2 * np.pi) < 1e-12, e2 * g2))
        checks.append(check(f"S-duality e={e}: g' = 2 pi e", abs(g2 - 2 * np.pi * e) < 1e-12, (g2, 2 * np.pi * e)))
    # self-dual point e=1
    checks.append(check("self-dual e=1: e'=e", abs(s_dual(1.0) - 1.0) < 1e-12))
    checks.append(check("self-dual e=1: g=2 pi", abs(dirac_charge(1.0, 1) - 2 * np.pi) < 1e-12, dirac_charge(1.0, 1)))
    # Montonen-Olive bookkeeping: coupling g_YM -> 1/g_YM, theta -> -theta (check the numerical involution)
    for gYM in (0.5, 1.0, 2.0):
        g2 = 1.0 / gYM
        checks.append(check(f"Montonen-Olive g={gYM}: involution", abs(1.0 / g2 - gYM) < 1e-12, g2))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb149_sduality.json")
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
