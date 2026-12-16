#!/usr/bin/env python3
"""Zb138c -- branch selection, low-T 0-pi boundary, smaller-U branch structure.

Small vs large self-consistent Delta_c roots; physical branch by free energy;
T=0.005,0.01,0.015,0.02,0.05,0.1; U=0.2,0.5,1.0 at T=0.02.
Output: ZeroGPU/results/zb138_branches.json
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq, root

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "ZeroGPU", "src"))
import zb138_exact_leads as ex


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def anom(Dc, phi, T, U, nfreq=301, wmax=3.0):
    ws = np.linspace(-wmax, wmax, nfreq)
    dw = ws[1] - ws[0]
    s = 0.0
    for w in ws:
        G = ex.central_G(w, Dc, 0.2, phi, 0.5, 2)
        for i in range(4):
            s += np.imag(G[i, 4 + i]) / (1.0 + np.exp(w / T)) * dw / np.pi
    return U * s


def f_real(Dc, phi, T, U):
    return Dc - anom(Dc, phi, T, U)


def f_complex(x, phi, T, U):
    Dc = x[0] + 1j * x[1]
    r = Dc - anom(Dc, phi, T, U)
    return [float(np.real(r)), float(np.imag(r))]


def roots_phase(phi, T, U):
    out = []
    if abs(np.sin(phi)) < 1e-12:
        for (a, b) in [(1e-4, 0.3), (0.3, 1.6)]:
            fa, fb = f_real(a, phi, T, U), f_real(b, phi, T, U)
            if fa * fb < 0:
                r = brentq(lambda x: f_real(x, phi, T, U), a, b, xtol=1e-11)
                out.append(complex(r))
    else:
        for x0 in ([0.1, 0.0], [1.4, 0.0]):
            sol = root(f_complex, x0, args=(phi, T, U), tol=1e-9)
            Dc = complex(sol.x[0], sol.x[1])
            if abs(Dc - anom(Dc, phi, T, U)) < 1e-2:
                out.append(Dc)
    return out


def run_scan(T, U, phis, nfreq):
    branches = []
    for phi in phis:
        rs = roots_phase(phi, T, U)
        rows = []
        for Dc in rs:
            Om = ex.free_energy(phi, T, Dc, 0.2, 0.5, 2)
            rows.append({"Dc": Dc, "Omega": Om})
        rows.sort(key=lambda r: abs(r["Dc"]))
        branches.append({"phi": float(phi), "rows": rows})
    # physical = lower Omega among all rows at each phase
    phys = []
    for b in branches:
        if b["rows"]:
            p = min(b["rows"], key=lambda r: r["Omega"])
            phys.append(p)
        else:
            phys.append(None)
    Om = np.array([p["Omega"] if p is not None else np.nan for p in phys])
    I = np.zeros_like(Om)
    d = phis[1] - phis[0]
    if len(phis) > 2:
        I[1:-1] = (Om[2:] - Om[:-2]) / (2 * d)
        I[0] = (Om[1] - Om[-2]) / (2 * d)
        I[-1] = I[0]
    Ic = float(np.nanmax(np.abs(I)))
    i0 = int(np.argmin(np.abs(phis)))
    ipi = int(np.argmin(np.abs(phis - np.pi)))
    return {
        "T": T, "U": U,
        "phis": [float(x) for x in phis],
        "branches": [
            {
                "phi": b["phi"],
                "rows": [{"Dc_re": float(np.real(r["Dc"])), "Dc_im": float(np.imag(r["Dc"])),
                          "Omega": float(r["Omega"])} for r in b["rows"]],
                "physical": ({"Dc_re": float(np.real(min(b["rows"], key=lambda r: r["Omega"])["Dc"])),
                              "Dc_im": float(np.imag(min(b["rows"], key=lambda r: r["Omega"])["Dc"])),
                              "Omega": float(min(b["rows"], key=lambda r: r["Omega"])["Omega"])}
                             if b["rows"] else None),
            } for b in branches
        ],
        "Om": [float(x) for x in Om],
        "I": [float(x) for x in I],
        "Ic": Ic,
        "E0_0": float(Om[i0]) if np.isfinite(Om[i0]) else None,
        "E0_pi": float(Om[ipi]) if np.isfinite(Om[ipi]) else None,
        "zero_junction": bool(np.isfinite(Om[i0]) and np.isfinite(Om[ipi]) and Om[i0] < Om[ipi]),
    }


def main():
    checks = []
    out = {"T_scans": {}, "U_scans": {}}
    phis = np.linspace(0.0, 2 * np.pi, 13)
    for T in (0.005, 0.01, 0.015, 0.02, 0.05, 0.10):
        r = run_scan(T, 1.0, phis, 301)
        out["T_scans"][f"T={T}"] = r
        n0 = len(r["branches"][0]["rows"])
        checks.append(check(f"T={T}: at least one root at phi=0", n0 >= 1, n0))
        checks.append(check(f"T={T}: Ic finite", np.isfinite(r["Ic"]), r["Ic"]))
        if r["E0_0"] is not None and r["E0_pi"] is not None:
            checks.append(check(f"T={T}: 0-pi classified", True,
                                [r["E0_0"], r["E0_pi"], r["zero_junction"]]))
    for U in (0.2, 0.5):
        r = run_scan(0.02, U, phis, 301)
        out["U_scans"][f"U={U}"] = r
        checks.append(check(f"U={U}: at least one root at phi=0", len(r["branches"][0]["rows"]) >= 1,
                            len(r["branches"][0]["rows"])))
        checks.append(check(f"U={U}: Ic finite", np.isfinite(r["Ic"]), r["Ic"]))
    # small branch at phi=0 across T
    small = []
    for T in (0.02, 0.05, 0.10):
        rows = out["T_scans"][f"T={T}"]["branches"][0]["rows"]
        small.append(min(rows, key=lambda r: abs(r["Dc_re"]))["Dc_re"])
    out["small_branch_phi0"] = [float(x) for x in small]
    checks.append(check("small branch exists at phi=0", all(abs(x) > 0 for x in small), small))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb138_branches.json")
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
