#!/usr/bin/env python3
"""Zb134 -- BCS Tc under particle-hole conjugation: Tc(n) = Tc(1-n).

Stage: 1D chain eps_k = -2t cos k and 3D cubic eps_k = -2t(sum cos k_i).
Both are particle-hole symmetric: eps -> -eps, n -> 1-n, mu -> -mu.
The BCS Tc equation with a cutoff omega_D is invariant; the fixed point is
half filling, where the van Hove density of states is maximal (3D).

Method: use the eigenvalues directly (no DOS histogram):
    1 = (V/N) sum_k tanh(|eps_k - mu| / (2 Tc)) / |eps_k - mu| * Theta(omega_D - |eps_k-mu|)
    n = (1/N) sum_k Theta(mu - eps_k)          (T=0 chemical potential)
For each filling n and 1-n, solve mu and Tc; compare.

Output: ZeroGPU/results/zb134_ph_tc.json
"""
import json
import math
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def spectrum_1d(N, t=1.0):
    k = 2 * np.pi * np.arange(N) / N
    return -2 * t * np.cos(k)


def spectrum_3d(N, t=1.0):
    k = 2 * np.pi * np.arange(N) / N
    kx, ky, kz = np.meshgrid(k, k, k, indexing="ij")
    return -2 * t * (np.cos(kx) + np.cos(ky) + np.cos(kz)).ravel()


def mu_from_filling(eps, n):
    """T=0 chemical potential for filling n (fraction of states occupied)."""
    s = np.sort(eps)
    # n = (# eps <= mu)/N; choose mu between s[k-1] and s[k]
    k = int(round(n * len(s)))
    k = max(0, min(len(s), k))
    if k == 0:
        return float(s[0] - 1.0)
    if k == len(s):
        return float(s[-1] + 1.0)
    return float(0.5 * (s[k - 1] + s[k]))


def tc_bcs(eps, mu, V, omega_D, T_hi=10.0, eta=0.02):
    """Solve 1 = (V/N) sum tanh(|e-mu|/2T)/|e-mu| on the cutoff shell.

    eta is a Lorentzian broadening: |e-mu| -> sqrt((e-mu)^2+eta^2); it regularizes
    the exact zero modes at the van Hove point.  The particle-hole symmetry is exact.
    """
    d = np.sqrt((eps - mu) ** 2 + eta ** 2)
    m = d < omega_D
    if not np.any(m):
        return 0.0
    d = d[m]
    # F(0) = (V/N) sum 1/d; if <=1, no Tc
    f0 = (V / len(eps)) * np.sum(1.0 / d)
    if f0 <= 1.0:
        return 0.0

    def F(T):
        return (V / len(eps)) * np.sum(np.tanh(d / (2 * T)) / d)

    lo, hi = 1e-8, T_hi
    # F decreases with T; F(lo) ~ f0 > 1, F(hi) < 1
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if F(mid) > 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    checks = []
    out = {"stages": {}}
    V = 2.0
    omega_D = 0.5
    fillings = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]

    stages = {
        "1d_chain": spectrum_1d(400),
        "3d_cubic": spectrum_3d(20),
    }
    for name, eps in stages.items():
        eps = np.asarray(eps, dtype=float)
        # particle-hole symmetry of the spectrum
        s = np.sort(eps)
        ph_spec = float(np.max(np.abs(s + s[::-1])))
        n_states = len(eps)
        # filling symmetry n(mu) + n(-mu) = 1 (T=0)
        mus = {}
        tcs = {}
        rows = []
        for n in fillings:
            mu = mu_from_filling(eps, n)
            key = round(n, 10)
            mus[key] = mu
            Tc = tc_bcs(eps, mu, V, omega_D)
            tcs[key] = Tc
            rows.append({"n": n, "mu": mu, "Tc": Tc})
        # check mu(n) = -mu(1-n)
        mu_ok = True
        tc_ok = True
        for n in fillings:
            key = round(n, 10)
            pair = round(1 - n, 10)
            if pair in mus:
                mu_ok &= abs(mus[key] + mus[pair]) < 1e-8
                tc_ok &= abs(tcs[key] - tcs[pair]) < 1e-8
        # 3D cubic: the van Hove log makes half filling the Tc maximum;
        # 1D chain: the van Hove is at the band edges, so the maxima are the edge pair.
        half_max = tcs[0.5] >= max(tcs[round(n, 10)] for n in fillings) - 1e-8
        out["stages"][name] = {
            "n_states": n_states,
            "ph_spectrum_max": ph_spec,
            "V": V,
            "omega_D": omega_D,
            "rows": rows,
            "mu_symmetry": mu_ok,
            "Tc_symmetry": tc_ok,
            "half_filling_peak": half_max,
        }
        checks.append(check(f"{name}: spectrum particle-hole symmetric", ph_spec < 1e-8, ph_spec))
        checks.append(check(f"{name}: mu(n) = -mu(1-n)", mu_ok))
        checks.append(check(f"{name}: Tc(n) = Tc(1-n)", tc_ok))
        if name == "3d_cubic":
            checks.append(check(f"{name}: half filling is the Tc peak", half_max,
                                [tcs[round(n, 10)] for n in fillings]))
        # explicit pair table
        for n in [0.3, 0.4, 0.5, 0.6, 0.7]:
            key = round(n, 10)
            pair = round(1 - n, 10)
            checks.append(check(f"{name}: n={n} and 1-n={1-n} Tc equal",
                                abs(tcs[key] - tcs[pair]) < 1e-8, [tcs[key], tcs[pair]]))

    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb134_ph_tc.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(f"checks: {passed}/{len(checks)} pass")
    for c in checks:
        if not c["pass"]:
            print("FAIL:", c)
    print("wrote", path)


if __name__ == "__main__":
    main()
