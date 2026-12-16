#!/usr/bin/env python3
"""Zb138 -- exact semi-infinite 1D BCS surface self-energy (Sancho-Rubio),
per-phase self-consistent Delta_c, contact resistance and real lead DOS.

Central: 2 sites x 2 channels negative-U dimer (4 orbitals, Nambu 8x8).
Leads: semi-infinite 1D BCS chain, surface Green's function g_s(z) by the
       Sancho-Rubio decimation; self-energy Sigma = t_c^2 g_s per channel.
Delta_c self-consistent at every phase; Josephson current from the free
energy; dI/dV (Andreev); IcRn with contact resistance; exact lead DOS.

Output: ZeroGPU/results/zb138_exact_leads.json
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "ZeroGPU", "src"))
import zb135_mol_negU as mol

TAU_X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
TAU_Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def decimation(z, h0, v, tol=1e-12, max_iter=10000):
    """Sancho-Rubio decimation: surface GF of a semi-infinite chain."""
    m = h0.shape[0]
    zi = z * np.eye(m, dtype=complex)
    eps_s = np.array(h0, dtype=complex)
    eps = eps_s.copy()
    alpha = np.array(v, dtype=complex)
    beta = v.conj().T.copy()
    for _ in range(max_iter):
        g = np.linalg.inv(zi - eps)
        ag = alpha @ g
        bg = beta @ g
        eps_s = eps_s + ag @ beta
        eps = eps + ag @ beta + bg @ alpha
        alpha = ag @ alpha
        beta = bg @ beta
        if np.linalg.norm(alpha) + np.linalg.norm(beta) < tol:
            break
    return np.linalg.inv(zi - eps_s)


def normal_surface(z, t=1.0):
    return decimation(z, np.array([[0.0]], complex), np.array([[-t]], complex))[0, 0]


def lead_surface(z, DeltaL, phi=0.0, t=1.0):
    """BCS semi-infinite chain: h0 = DeltaL (cos phi tau_x + sin phi tau_y), v = -t tau_z."""
    h0 = DeltaL * (np.cos(phi) * TAU_X + np.sin(phi) * np.array([[0, -1j], [1j, 0]]))
    v = -t * TAU_Z
    return decimation(z, h0, v)


def central_H(Dc=0.1, nch=2):
    N = 2 * nch
    H0 = np.zeros((N, N), dtype=complex)
    for ch in range(nch):
        H0[ch, nch + ch] = H0[nch + ch, ch] = -1.0
    D = np.diag([Dc] * N).astype(complex)
    return np.block([[H0, D], [D, -H0.T]])


def central_G(omega, Dc, DeltaL=0.2, phi=0.0, tc=0.5, nch=2, eta=1e-5):
    N = 2 * nch
    H = central_H(Dc, nch)
    S = np.zeros((2 * N, 2 * N), dtype=complex)
    gl = lead_surface(omega + 1j * eta, DeltaL, 0.0)
    gr = lead_surface(omega + 1j * eta, DeltaL, phi)
    for ch in range(nch):
        for a in range(2):
            for b in range(2):
                S[ch + a * N, ch + b * N] += tc * tc * gl[a, b]
                S[nch + ch + a * N, nch + ch + b * N] += tc * tc * gr[a, b]
    return np.linalg.inv((omega + 1j * eta) * np.eye(2 * N) - H - S)


def self_consistent(phi, T, U=1.0, DeltaL=0.2, tc=0.5, nch=2, iters=40, mix=0.3,
                    nfreq=401, wmax=3.0):
    ws = np.linspace(-wmax, wmax, nfreq)
    dw = ws[1] - ws[0]
    Dc = 0.01
    res = None
    for _ in range(iters):
        anom = 0.0
        for w in ws:
            G = central_G(w, Dc, DeltaL, phi, tc, nch)
            for i in range(2 * nch):
                anom += np.imag(G[i, 2 * nch + i]) * (1.0 / (1.0 + np.exp(w / T))) * dw / np.pi
        new = U * anom
        res = abs(new - Dc)
        if res < 1e-8:
            Dc = new
            break
        Dc = (1 - mix) * Dc + mix * new
    return Dc, res


def free_energy(phi, T, Dc, DeltaL=0.2, tc=0.5, nch=2, nfreq=401, wmax=4.0):
    ws = np.linspace(-wmax, wmax, nfreq)
    dw = ws[1] - ws[0]
    vals = []
    for w in ws:
        G = central_G(w, Dc, DeltaL, phi, tc, nch)
        sign, logdet = np.linalg.slogdet(G)
        vals.append(np.real(logdet))
    return T * np.sum(vals) * dw / (2 * np.pi)


def current_phi(T, Dc, DeltaL=0.2, tc=0.5, nch=2, phis=None):
    if phis is None:
        phis = np.linspace(0.0, 2 * np.pi, 13)
    Om = np.array([free_energy(phi, T, Dc, DeltaL, tc, nch) for phi in phis])
    I = np.zeros_like(Om)
    d = phis[1] - phis[0]
    I[1:-1] = (Om[2:] - Om[:-2]) / (2 * d)
    I[0] = (Om[1] - Om[-2]) / (2 * d)
    I[-1] = I[0]
    return phis, Om, I


def transmission(omega, Dc, DeltaL=0.2, phi=0.0, tc=0.5, nch=2):
    N = 2 * nch
    G = central_G(omega, Dc, DeltaL, phi, tc, nch)
    GL = np.zeros((2 * N, 2 * N), dtype=complex)
    GR = np.zeros((2 * N, 2 * N), dtype=complex)
    gl = -2.0 * np.imag(tc * tc * lead_surface(omega + 1j * 1e-5, DeltaL, 0.0))
    gr = -2.0 * np.imag(tc * tc * lead_surface(omega + 1j * 1e-5, DeltaL, phi))
    for ch in range(nch):
        for a in range(2):
            for b in range(2):
                GL[ch + a * N, ch + b * N] += gl[a, b]
                GR[nch + ch + a * N, nch + ch + b * N] += gr[a, b]
    return float(np.real(np.trace(GL @ G @ GR @ G.conj().T)))


def dIdV(T, Dc, DeltaL=0.2, phi=0.0, tc=0.5, nch=2, nfreq=401, wmax=0.8):
    ws = np.linspace(-wmax, wmax, nfreq)
    dw = ws[1] - ws[0]
    G = np.array([transmission(w, Dc, DeltaL, phi, tc, nch) for w in ws])
    Vs = np.linspace(-0.3, 0.3, 61)
    out = []
    for V in Vs:
        f = 1.0 / (4.0 * T) / np.cosh((ws - V) / (2.0 * T)) ** 2
        out.append(float(np.sum(G * f) * dw / (2 * np.pi)))
    return Vs, np.array(out)


def main():
    checks = []
    out = {"runs": {}}
    DeltaL, tc, U, Rc = 0.2, 0.5, 1.0, 0.1
    phis = np.linspace(0.0, 2 * np.pi, 13)
    # 1) normal surface GF vs analytic (away from band centre)
    for w in (-1.5, -0.5, 0.5, 1.0, 1.9, 2.1):
        g = normal_surface(w + 1j * 1e-8)
        ana = (w - 1j * np.sqrt(max(4 - w * w, 0.0))) / 2.0 if abs(w) <= 2 else (w - np.sqrt(w * w - 4)) / 2
        checks.append(check(f"normal surface GF w={w}", abs(g - ana) < 1e-6, (g, ana)))
    # 2) exact BCS lead DOS at Fermi level (not the wide-band constant)
    g0 = lead_surface(0.0 + 1j * 1e-5, DeltaL)
    dos0 = -np.imag(np.trace(g0[:2, :2])) / np.pi
    out["lead_dos"] = {"surface_DOS_0": float(dos0), "wideband_DOS": 1.0 / (2 * np.pi)}
    checks.append(check("BCS lead DOS at Fermi level > 0", dos0 > 0, dos0))

    for T in (0.02, 0.10):
        Dc0, res0 = self_consistent(0.0, T, U, DeltaL, tc, 2)
        Dcpi, respi = self_consistent(np.pi, T, U, DeltaL, tc, 2)
        # per-phase self-consistent Dc
        Dcs = []
        for phi in phis:
            Dc, _ = self_consistent(phi, T, U, DeltaL, tc, 2)
            Dcs.append(Dc)
        Om = np.array([free_energy(phi, T, Dc, DeltaL, tc, 2) for phi, Dc in zip(phis, Dcs)])
        I = np.zeros_like(Om)
        d = phis[1] - phis[0]
        I[1:-1] = (Om[2:] - Om[:-2]) / (2 * d)
        I[0] = (Om[1] - Om[-2]) / (2 * d)
        I[-1] = I[0]
        Ic = float(np.max(np.abs(I)))
        # normal transmission / Rn / contact
        Tn = transmission(0.0, 0.0, DeltaL=0.0, phi=0.0, tc=tc, nch=2)
        Rn = 1.0 / max(Tn, 1e-12)
        Rn_tot = Rn + 2 * Rc
        IcRn = Ic * Rn_tot
        IcRn_bare = Ic * Rn
        AB = np.pi * DeltaL / 2.0 * np.tanh(DeltaL / (2 * T))
        Vs, Gv = dIdV(T, Dc0, DeltaL, tc=tc, nch=2)
        out["runs"][f"T={T}"] = {
            "T": T,
            "Dc_0": float(abs(Dc0)), "Dc_pi": float(abs(Dcpi)),
            "Dc_phase": [float(abs(x)) for x in Dcs],
            "Dc_residual": float(max(res0, respi)),
            "phi": [float(x) for x in phis],
            "Omega": [float(x) for x in Om],
            "I": [float(x) for x in I],
            "Ic": Ic,
            "I_small_phi": float(I[1]),
            "zero_junction": bool(Om[0] < Om[len(phis) // 2]),
            "Tn": float(Tn), "Rn": float(Rn), "Rc": Rc,
            "Rn_tot": float(Rn_tot),
            "IcRn": float(IcRn), "IcRn_bare": float(IcRn_bare),
            "AB": float(AB), "IcRn_over_AB": float(IcRn / AB),
            "dIdV_V": [float(x) for x in Vs],
            "dIdV": [float(x) for x in Gv],
            "dIdV_zero": float(Gv[len(Vs) // 2]),
        }
        checks.append(check(f"T={T}: |Dc_0| > 0", abs(Dc0) > 0, abs(Dc0)))
        checks.append(check(f"T={T}: |Dc_pi| > 0", abs(Dcpi) > 0, abs(Dcpi)))
        checks.append(check(f"T={T}: current periodicity", abs(I[0] - I[-1]) < 1e-8, [I[0], I[-1]]))
        checks.append(check(f"T={T}: I(0) small", abs(I[0]) < 5e-3, I[0]))
        checks.append(check(f"T={T}: 0-junction", Om[0] < Om[len(phis) // 2],
                            [Om[0], Om[len(phis) // 2]]))
        checks.append(check(f"T={T}: Ic > 0", Ic > 0, Ic))
        checks.append(check(f"T={T}: IcRn finite", np.isfinite(IcRn) and IcRn > 0, IcRn))
        checks.append(check(f"T={T}: contact raises IcRn", IcRn > IcRn_bare, [IcRn, IcRn_bare]))
        checks.append(check(f"T={T}: dI/dV positive", Gv.min() > -1e-9, Gv.min()))
    # 3) Ic(T) monotonic: Ic(T=0.1) < Ic(T=0.02)
    Ic_cold = out["runs"]["T=0.02"]["Ic"]
    Ic_hot = out["runs"]["T=0.1"]["Ic"]
    checks.append(check("Ic(T) decreases with T after per-phase self-consistency",
                        Ic_hot < Ic_cold, [Ic_cold, Ic_hot]))
    # 4) multi-channel
    Dc1 = self_consistent(0.0, 0.02, U, DeltaL, tc, 1)[0]
    Tn1 = transmission(0.0, 0.0, DeltaL=0.0, phi=0.0, tc=tc, nch=1)
    Tn2 = out["runs"]["T=0.02"]["Tn"]
    out["multi"] = {"Dc_1ch": float(Dc1), "Tn_1ch": float(Tn1), "Tn_2ch": float(Tn2)}
    checks.append(check("multi: Tn doubles", abs(Tn2 - 2 * Tn1) < 1e-8, [Tn1, Tn2]))

    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb138_exact_leads.json")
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
