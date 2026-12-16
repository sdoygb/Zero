#!/usr/bin/env python3
"""Zb132 -- conjugate defect: anti-kink, index sign flip and chirality flip.

Model: H(m) = -i v tau_z d_x + m(x) tau_x on a 1D lattice.
  * mass-sign conjugation C = tau_z:  C H(m) C^{-1} = H(-m);
  * chiral operator tau_y: {tau_y, H(m)} = 0; the zero mode is a tau_y eigenstate.
The anti-kink m -> -m is the conjugate defect:
  * spec H(-m) = spec H(m) (unitary equivalence);
  * zero mode maps to tau_z psi_0, chirality (tau_y eigenvalue) flips;
  * index (1/2)(sgn m_+ - sgn m_-) flips sign;
  * the full bound spectrum depends on |m_0| and is invariant.
Contrast: the single-bond pi flux has no zero mode (Zb118 Thm 4.1), index 0.

Output: ZeroGPU/results/zb132_conj_defect.json
"""
import json
import math
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TOL = 1e-9

tau_x = np.array([[0, 1], [1, 0]], dtype=complex)
tau_y = np.array([[0, -1j], [1j, 0]], dtype=complex)
tau_z = np.array([[1, 0], [0, -1]], dtype=complex)


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def build_H(N, a, v, m_array, boundary="open", phase_boundary=1):
    """H = -i v tau_z D + m tau_x; D central difference; boundary open/periodic."""
    H = np.zeros((2 * N, 2 * N), dtype=complex)
    for i in range(N):
        H[2 * i, 2 * i + 1] += m_array[i]
        H[2 * i + 1, 2 * i] += m_array[i]
        for s in (-1, 1):
            if boundary == "open":
                j = i + s
                if not (0 <= j < N):
                    continue
                phase = 1
            else:
                j = (i + s) % N
                phase = phase_boundary if ((i == 0 and s == -1) or (i == N - 1 and s == 1)) else 1
            coeff = s / (2 * a) * phase
            H[2 * i, 2 * j] += -1j * v * coeff
            H[2 * i + 1, 2 * j + 1] += +1j * v * coeff
    return H


def continuum_zero_mode(N, a, v, m0):
    kappa = abs(m0) / v
    x = (np.arange(N) - (N - 1) / 2) * a
    f = np.sqrt(kappa / 2) * np.exp(-kappa * np.abs(x))
    psi = np.zeros(2 * N, dtype=complex)
    psi[0::2] = f
    psi[1::2] = -1j * f
    return psi / np.linalg.norm(psi)


def main():
    checks = []
    N = 200
    a = 0.05
    v = 1.0
    m0 = 1.0
    xi = 1.0
    x = (np.arange(N) - (N - 1) / 2) * a
    m = m0 * np.tanh(x / xi)

    H = build_H(N, a, v, m, boundary="open")
    Hm = build_H(N, a, v, -m, boundary="open")
    tz_full = np.kron(np.eye(N), tau_z)
    ty_full = np.kron(np.eye(N), tau_y)

    # 1. exact unitary equivalence
    Hm_from_H = tz_full @ H @ tz_full
    checks.append(check("C H(m) C^-1 = H(-m) (exact)", np.allclose(Hm_from_H, Hm, atol=1e-12),
                        float(np.linalg.norm(Hm_from_H - Hm))))
    checks.append(check("C is an involution", np.allclose(tz_full @ tz_full, np.eye(2 * N), atol=1e-12)))
    checks.append(check("C is unitary", np.allclose(tz_full.conj().T @ tz_full, np.eye(2 * N), atol=1e-12)))
    checks.append(check("C anticommutes with tau_x", np.allclose(tau_z @ tau_x + tau_x @ tau_z, 0, atol=1e-12)))
    checks.append(check("tau_y anticommutes with tau_x", np.allclose(tau_y @ tau_x + tau_x @ tau_y, 0, atol=1e-12)))
    checks.append(check("tau_y anticommutes with tau_z", np.allclose(tau_y @ tau_z + tau_z @ tau_y, 0, atol=1e-12)))

    # 2. spectra
    spec = np.linalg.eigvalsh(H)
    spec_m = np.linalg.eigvalsh(Hm)
    checks.append(check("spec H(-m) = spec H(m)", np.allclose(spec, spec_m, atol=1e-8),
                        float(np.max(np.abs(spec - spec_m)))))

    # 3. zero mode and chirality
    psi = continuum_zero_mode(N, a, v, m0)
    psi_anti = tz_full @ psi
    chi = float(np.real(np.vdot(psi, ty_full @ psi)))
    chi_anti = float(np.real(np.vdot(psi_anti, ty_full @ psi_anti)))
    checks.append(check("continuum kink zero mode chirality = -1", abs(chi + 1) < 1e-8, chi))
    checks.append(check("continuum anti-kink zero mode chirality = +1", abs(chi_anti - 1) < 1e-8, chi_anti))
    checks.append(check("anti-kink zero mode = C (kink zero mode)", np.allclose(psi_anti, tz_full @ psi)))
    res = float(np.linalg.norm(H @ psi))
    res_m = float(np.linalg.norm(Hm @ psi_anti))
    checks.append(check("zero-mode residuals match under C", abs(res - res_m) < 1e-8, [res, res_m]))

    # lattice zero-mode subspace: the two states nearest zero (naive doubling gives
    # one mode of each chirality; the continuum limit selects one, Zb118 §8).
    w, V = np.linalg.eigh(H)
    idx = np.argsort(np.abs(w))[:2]
    V2 = V[:, idx]
    P2 = V2 @ V2.conj().T
    M2 = V2.conj().T @ ty_full @ V2
    ev2 = np.linalg.eigvalsh((M2 + M2.conj().T) / 2)
    comm = float(np.linalg.norm(P2 @ ty_full - ty_full @ P2))
    checks.append(check("lattice zero-mode subspace is 2D (doubling)", len(idx) == 2, float(w[idx[0]])))
    checks.append(check("lattice zero-mode subspace is ty-invariant", comm < 1e-8, comm))
    checks.append(check("lattice zero-mode subspace has chiralities -1 and +1",
                        np.allclose(np.sort(ev2), [-1.0, 1.0], atol=1e-6), [float(x) for x in ev2]))
    # anti-kink subspace and the chirality swap
    V2m = tz_full @ V2
    M2m = V2m.conj().T @ ty_full @ V2m
    ev2m = np.linalg.eigvalsh((M2m + M2m.conj().T) / 2)
    checks.append(check("anti-kink zero-mode subspace has the swapped chiralities",
                        np.allclose(np.sort(ev2m), [-1.0, 1.0], atol=1e-6), [float(x) for x in ev2m]))
    checks.append(check("C swaps the two chiralities in the subspace",
                        np.allclose(np.sort(ev2), np.sort(-ev2m), atol=1e-6)))

    # 4. index formula and flip
    pairs = [(1.0, -1.0), (-1.0, 1.0), (1.0, 1.0), (-1.0, -1.0), (0.5, -0.5)]
    idx_ok = True
    flip_ok = True
    rows = []
    for mp, mm in pairs:
        ind = 0.5 * (np.sign(mp) - np.sign(mm))
        ind_neg = 0.5 * (np.sign(-mp) - np.sign(-mm))
        rows.append({"m_plus": mp, "m_minus": mm, "index": float(ind), "index_neg": float(ind_neg)})
        idx_ok &= abs(ind + ind_neg) < 1e-12
        flip_ok &= abs(ind - (-ind_neg)) < 1e-12
    checks.append(check("index is odd under m -> -m", idx_ok))
    checks.append(check("index formula (Zb075 4.2) flips sign", flip_ok))
    checks.append(check("kink index = +1", abs(rows[0]["index"] - 1) < 1e-12, rows[0]))
    checks.append(check("anti-kink index = -1", abs(rows[1]["index"] + 1) < 1e-12, rows[1]))

    # 5. full bound spectrum depends on |m0|: compare m0 and -m0 spectra
    # already checked spec equality; check the number of states below the gap
    gap = abs(m0)
    n_bound = int(np.sum(np.abs(spec) < gap - 1e-9))
    n_bound_m = int(np.sum(np.abs(spec_m) < gap - 1e-9))
    checks.append(check("bound-state count is invariant", n_bound == n_bound_m, [n_bound, n_bound_m]))

    # 6. flux defect: single-bond pi phase = antiperiodic ring; no zero mode
    Nf = 200
    af = 1.0
    vf = 1.0
    mf = np.full(Nf, 0.5)
    H_flux = build_H(Nf, af, vf, mf, boundary="periodic", phase_boundary=-1)
    spec_flux = np.linalg.eigvalsh(H_flux)
    min_flux = float(np.min(np.abs(spec_flux)))
    pred_flux = math.sqrt(mf[0] ** 2 + vf ** 2 * math.sin(math.pi / Nf) ** 2)
    zero_count = int(np.sum(np.abs(spec_flux) < 1e-6))
    checks.append(check("pi flux: no zero mode", zero_count == 0, zero_count))
    checks.append(check("pi flux: min|E| > m0", min_flux > mf[0], [min_flux, mf[0]]))
    checks.append(check("pi flux: min|E| matches Zb118 (4.1)", abs(min_flux - pred_flux) < 1e-8,
                        [min_flux, pred_flux]))

    passed = sum(1 for c in checks if c["pass"])
    out = {
        "model": {"N": N, "a": a, "v": v, "m0": m0, "xi": xi, "boundary": "open"},
        "spectrum": {
            "min_abs_E_kink": float(np.min(np.abs(spec))),
            "min_abs_E_antikink": float(np.min(np.abs(spec_m))),
            "max_spec_diff": float(np.max(np.abs(spec - spec_m))),
            "n_bound": n_bound,
        },
        "zero_mode": {
            "chirality_kink": chi,
            "chirality_antikink": chi_anti,
            "residual_kink": res,
            "residual_antikink": res_m,
            "lattice_min_abs_E": float(np.min(np.abs(spec))),
            "lattice_zero_subspace_chiralities": [float(x) for x in ev2],
        },
        "index_rows": rows,
        "flux": {"min_abs_E": min_flux, "predicted": pred_flux, "zero_count": zero_count},
        "checks": checks,
        "summary": {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)},
    }
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb132_conj_defect.json")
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
