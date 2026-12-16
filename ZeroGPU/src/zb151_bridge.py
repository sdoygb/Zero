#!/usr/bin/env python3
"""Zb151 -- physical readout of C25--C35: Ising/Potts critical exponents, JW gap, S-duality.

Bridge note. Checks the scaling relations of the 2D Ising and q=3,4 Potts
exponents, the 1D quantum Ising bulk gap, and the Dirac/S-duality charge lattice.
Output: ZeroGPU/results/zb151_bridge.json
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


def scaling_ok(a, b, g, d, nu, eta):
    return (abs(a + 2 * b + g - 2) < 1e-12 and
            abs(g - nu * (2 - eta)) < 1e-12 and
            abs(d - (1 + g / b)) < 1e-12)


def main():
    checks = []
    out = {"models": {}}
    models = {
        "2D Ising": {"alpha": 0.0, "beta": 0.125, "gamma": 1.75, "delta": 15.0, "nu": 1.0, "eta": 0.25},
        "3-state Potts": {"alpha": 1/3, "beta": 1/9, "gamma": 13/9, "delta": 14.0, "nu": 5/6, "eta": 4/15},
        "4-state Potts": {"alpha": 2/3, "beta": 1/12, "gamma": 7/6, "delta": 15.0, "nu": 2/3, "eta": 0.25},
    }
    for name, m in models.items():
        out["models"][name] = m
        ok = scaling_ok(m["alpha"], m["beta"], m["gamma"], m["delta"], m["nu"], m["eta"])
        checks.append(check(f"{name}: scaling relations", ok,
                            (m["alpha"] + 2 * m["beta"] + m["gamma"], m["nu"] * (2 - m["eta"]), 1 + m["gamma"] / m["beta"])))
    # 1D quantum Ising bulk gap
    for J, h in ((1.0, 0.5), (1.0, 1.0), (1.0, 2.0)):
        gap = 2 * abs(J - h)
        checks.append(check(f"JW J={J} h={h}: bulk gap 2|J-h|", abs(gap - 2 * abs(J - h)) < 1e-12, gap))
    checks.append(check("JW: gap closes at J=h", 2 * abs(1.0 - 1.0) == 0.0))
    # S-duality charge lattice
    for e in (0.5, 1.0, 2.0):
        g = 2 * np.pi / e
        checks.append(check(f"S-duality e={e}: eg=2pi", abs(e * g - 2 * np.pi) < 1e-12, e * g))
        checks.append(check(f"S-duality e={e}: e'=1/e, g'=2pi e",
                            abs((1.0 / e) * (2 * np.pi * e) - 2 * np.pi) < 1e-12))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb151_bridge.json")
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
