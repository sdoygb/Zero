#!/usr/bin/env python3
"""Zb154 -- quantum plane at a root of unity and the finite-group Fourier/Weil readout.

Quantum plane A_q with q = exp(2 pi i / N); finite Heisenberg group H_N;
the Weil (Schrodinger) representation on C^N; the finite Fourier transform
diagonalizes the translation part. Checks the root-of-unity order and the
unitarity of the finite Fourier transform.
Output: ZeroGPU/results/zb154_quantum_finite.json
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


def finite_fourier(N):
    w = np.exp(2j * np.pi / N)
    F = np.array([[w ** (j * k) for k in range(N)] for j in range(N)]) / np.sqrt(N)
    return F


def main():
    checks = []
    out = {"examples": {}}
    for N in (2, 3, 4, 5):
        q = np.exp(2j * np.pi / N)
        out["examples"][f"N={N}"] = {"q": q}
        checks.append(check(f"N={N}: q^N=1", abs(q ** N - 1) < 1e-12, q ** N))
        checks.append(check(f"N={N}: q order N", abs(q ** N - 1) < 1e-12 and (N == 1 or abs(q - 1) > 1e-9)))
        F = finite_fourier(N)
        checks.append(check(f"N={N}: F unitary", np.allclose(F.conj().T @ F, np.eye(N)), None))
        checks.append(check(f"N={N}: F^4=1", np.allclose(F @ F @ F @ F, np.eye(N)), None))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb154_quantum_finite.json")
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
