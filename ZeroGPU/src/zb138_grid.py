#!/usr/bin/env python3
"""Zb138d -- grid convergence of 0-pi, small-branch Ic(T), critical U.

Grids 201/301/401/601/801 at T=0.02 (large/small roots at phi=0,pi).
Small-branch Ic(T) at T=0.02/0.05/0.1.
Critical U at phi=0 with a wide bracket [1e-4, 2.0].
Output: ZeroGPU/results/zb138_grid.json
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


def anom(Dc, phi, T, U=1.0, nfreq=401, wmax=3.0):
    ws = np.linspace(-wmax, wmax, nfreq)
    dw = ws[1] - ws[0]
    s = 0.0
    for w in ws:
        G = ex.central_G(w, Dc, 0.2, phi, 0.5, 2)
        for i in range(4):
            s += np.imag(G[i, 4 + i]) / (1.0 + np.exp(w / T)) * dw / np.pi
    return U * s


def f_real(Dc, phi, T, U, nfreq):
    return Dc - anom(Dc, phi, T, U, nfreq)


def roots_real(phi, T, U, nfreq, small=True):
    a, b = (1e-4, 0.3) if small else (0.3, 1.8)
    fa, fb = f_real(a, phi, T, U, nfreq), f_real(b, phi, T, U, nfreq)
    if fa * fb >= 0:
        return None
    return brentq(lambda x: f_real(x, phi, T, U, nfreq), a, b, xtol=1e-11)


def branch_scan(T, U, phis, nfreq, small):
    rows = []
    for phi in phis:
        r = roots_real(phi, T, U, nfreq, small)
        if r is None:
            rows.append(None)
            continue
        Om = ex.free_energy(phi, T, r, 0.2, 0.5, 2)
        rows.append({"phi": float(phi), "Dc": float(r), "Omega": float(Om)})
    vals = [r for r in rows if r is not None]
    if not vals:
        return None
    Om = np.array([r["Omega"] if r is not None else np.nan for r in rows])
    I = np.zeros_like(Om)
    d = phis[1] - phis[0]
    if len(phis) > 2:
        I[1:-1] = (Om[2:] - Om[:-2]) / (2 * d)
        I[0] = (Om[1] - Om[-2]) / (2 * d)
        I[-1] = I[0]
    i0 = int(np.argmin(np.abs(phis)))
    ipi = int(np.argmin(np.abs(phis - np.pi)))
    return {
        "T": T, "U": U, "small": small,
        "rows": rows,
        "Ic": float(np.nanmax(np.abs(I))),
        "E0_0": float(Om[i0]) if np.isfinite(Om[i0]) else None,
        "E0_pi": float(Om[ipi]) if np.isfinite(Om[ipi]) else None,
        "zero_junction": bool(np.isfinite(Om[i0]) and np.isfinite(Om[ipi]) and Om[i0] < Om[ipi]),
    }


def main():
    checks = []
    out = {"grids": {}, "small_Ic": {}, "critical_U": {}}
    phis = np.linspace(0.0, 2 * np.pi, 13)
    T = 0.02
    for nfreq in (201, 301, 401, 601, 801):
        large = {}
        small = {}
        for phi in (0.0, np.pi):
            l = roots_real(phi, T, 1.0, nfreq, small=False)
            s = roots_real(phi, T, 1.0, nfreq, small=True)
            large[str(phi)] = (float(l) if l is not None else None,
                               float(ex.free_energy(phi, T, l, 0.2, 0.5, 2)) if l is not None else None)
            small[str(phi)] = (float(s) if s is not None else None,
                               float(ex.free_energy(phi, T, s, 0.2, 0.5, 2)) if s is not None else None)
        out["grids"][str(nfreq)] = {"large": large, "small": small}
        checks.append(check(f"grid={nfreq}: large root at phi=0", large["0.0"][0] is not None,
                            large["0.0"]))
        checks.append(check(f"grid={nfreq}: large root at phi=pi", large["3.141592653589793"][0] is not None,
                            large["3.141592653589793"]))
    # small-branch Ic(T)
    for T in (0.02, 0.05, 0.10):
        r = branch_scan(T, 1.0, phis, 401, True)
        out["small_Ic"][str(T)] = r
        checks.append(check(f"small T={T}: scan exists", r is not None,
                            None if r is None else r["Ic"]))
        if r is not None:
            checks.append(check(f"small T={T}: Ic finite", np.isfinite(r["Ic"]), r["Ic"]))
    # critical U at phi=0
    for U in (0.2, 0.5, 0.8, 1.0):
        l = roots_real(0.0, T, U, 401, small=False)
        s = roots_real(0.0, T, U, 401, small=True)
        out["critical_U"][str(U)] = {"large": None if l is None else float(l),
                                     "small": None if s is None else float(s)}
        checks.append(check(f"U={U}: root exists (large or small)", (l is not None) or (s is not None),
                            [l, s]))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb138_grid.json")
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
