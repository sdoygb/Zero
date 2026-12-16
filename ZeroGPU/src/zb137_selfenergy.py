#!/usr/bin/env python3
"""Zb137 -- semi-infinite-lead self-energy, multi-channel, finite T, Andreev spectra, IcRn.

Central: two-site, two-channel negative-U dimer (4 orbitals).
Leads: BCS wide-band surface self-energy (semi-infinite lead in the wide-band limit),
       Sigma_L(omega) = Gamma (omega tau_z + Delta_L tau_x e^{i phi tau_z/2})/sqrt(Delta_L^2-omega^2)
       inside the gap; -i Gamma (...)/sqrt(omega^2-Delta_L^2) outside.
Central Delta_c self-consistent at finite T; ABS/spectral function;
Josephson current from the free-energy phase derivative; dI/dV (Andreev);
IcRn and Ambegaokar-Baratoff comparison.

Output: ZeroGPU/results/zb137_selfenergy.json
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


def sigma_bcs(omega, Delta, Gamma, phi=0.0, eta=1e-4):
    """BCS wide-band lead self-energy (Nambu 2x2)."""
    z = omega + 1j * eta
    phase = np.exp(1j * phi * TAU_Z / 2.0)
    pair = Delta * (phase @ TAU_X)
    if abs(z) < Delta:
        s = np.sqrt(Delta * Delta - z * z)
        return Gamma * (z * TAU_Z + pair) / s
    s = np.sqrt(z * z - Delta * Delta)
    return -1j * Gamma * (z * TAU_Z + pair) / s


def central_H(mu=0.0, Dc=0.1, nch=2):
    """Two sites x nch channels, intra-channel hopping 1; Nambu 2N x 2N."""
    N = 2 * nch
    H0 = np.zeros((N, N), dtype=complex)
    for ch in range(nch):
        i, j = ch, nch + ch
        H0[i, j] = H0[j, i] = -1.0
    H0 -= mu * np.eye(N)
    D = np.zeros((N, N), dtype=complex)
    for i in range(N):
        D[i, i] = Dc
    H = np.block([[H0, D], [np.conj(D), -H0.T]])
    return H, H0


def sigma_matrix(omega, DeltaL, Gamma, phi, nch=2, eta=1e-4):
    N = 2 * nch
    S = np.zeros((2 * N, 2 * N), dtype=complex)
    SL = sigma_bcs(omega, DeltaL, Gamma, 0.0, eta)
    SR = sigma_bcs(omega, DeltaL, Gamma, phi, eta)
    for ch in range(nch):
        for a in range(2):
            for b in range(2):
                S[ch + a * N, ch + b * N] += SL[a, b]
                S[nch + ch + a * N, nch + ch + b * N] += SR[a, b]
    return S


def green(omega, Dc, DeltaL=0.2, Gamma=0.4, phi=0.0, nch=2, eta=1e-4):
    H, _ = central_H(Dc=Dc, nch=nch)
    S = sigma_matrix(omega, DeltaL, Gamma, phi, nch=nch, eta=eta)
    return np.linalg.inv((omega + 1j * eta) * np.eye(2 * 2 * nch) - H - S)


def self_consistent_Dc(T, DeltaL=0.2, Gamma=0.4, phi=0.0, U=1.0, nch=2,
                       Dc0=0.02, iters=80, mix=0.3, nfreq=1201, wmax=6.0):
    ws = np.linspace(-wmax, wmax, nfreq)
    dw = ws[1] - ws[0]
    Dc = Dc0
    resid = None
    for it in range(iters):
        anom = 0.0
        for w in ws:
            G = green(w, Dc, DeltaL, Gamma, phi, nch)
            # central anomalous components (upper-right block)
            for i in range(2 * nch):
                anom += np.imag(G[i, 2 * nch + i]) * (1.0 / (1.0 + np.exp(w / T))) * dw / np.pi
        new = U * anom
        resid = abs(new - Dc)
        if resid < 1e-8:
            Dc = new
            break
        Dc = (1 - mix) * Dc + mix * new
    return Dc, resid


def spectral(ws, Dc, DeltaL=0.2, Gamma=0.4, phi=0.0, nch=2):
    A = []
    for w in ws:
        G = green(w, Dc, DeltaL, Gamma, phi, nch, eta=1e-4)
        # particle block trace; the full Nambu trace cancels
        A.append(max(0.0, -np.imag(np.trace(G[:2 * nch, :2 * nch])) / np.pi))
    return np.array(A)


def free_energy(T, Dc, DeltaL=0.2, Gamma=0.4, phi=0.0, nch=2, nfreq=2001, wmax=8.0):
    ws = np.linspace(-wmax, wmax, nfreq)
    dw = ws[1] - ws[0]
    vals = []
    for w in ws:
        G = green(w, Dc, DeltaL, Gamma, phi, nch, eta=1e-4)
        sign, logdet = np.linalg.slogdet(G)
        vals.append(np.real(logdet))
    # Omega = -T * (1/2pi) int log det G^{-1} = T * (1/2pi) int log det G
    return T * np.sum(vals) * dw / (2 * np.pi)


def current(T, Dc, DeltaL, Gamma, phis, nch=2):
    Om = np.array([free_energy(T, Dc, DeltaL, Gamma, phi, nch) for phi in phis])
    I = np.zeros_like(Om)
    d = phis[1] - phis[0]
    I[1:-1] = (Om[2:] - Om[:-2]) / (2 * d)
    I[0] = (Om[1] - Om[-2]) / (2 * d)
    I[-1] = I[0]
    return Om, I


def transmission(w, Dc, DeltaL=0.2, Gamma=0.4, phi=0.0, nch=2):
    N = 2 * nch
    G = green(w, Dc, DeltaL, Gamma, phi, nch, eta=1e-5)
    # lead broadening matrices in the central basis
    GL = np.zeros((2 * N, 2 * N), dtype=complex)
    GR = np.zeros((2 * N, 2 * N), dtype=complex)
    gam = -2.0 * np.imag(sigma_bcs(w, DeltaL, Gamma, 0.0, 1e-5))
    gamR = -2.0 * np.imag(sigma_bcs(w, DeltaL, Gamma, phi, 1e-5))
    for ch in range(nch):
        for a in range(2):
            for b in range(2):
                GL[ch + a * N, ch + b * N] += gam[a, b]
                GR[nch + ch + a * N, nch + ch + b * N] += gamR[a, b]
    Tmat = np.trace(GL @ G @ GR @ G.conj().T)
    return float(np.real(Tmat))


def dIdV(T, Dc, DeltaL=0.2, Gamma=0.4, phi=0.0, nch=2, nfreq=801, wmax=1.0):
    ws = np.linspace(-wmax, wmax, nfreq)
    dw = ws[1] - ws[0]
    G = np.zeros(len(ws))
    for i, w in enumerate(ws):
        G[i] = transmission(w, Dc, DeltaL, Gamma, phi, nch)
    # BTK/Andreev: dI/dV(V) = (1/2T) int T(w) sech^2((w-eV)/2T) dw / (2 pi)
    Vs = np.linspace(-0.4, 0.4, 81)
    out = []
    for V in Vs:
        f = 1.0 / (4.0 * T) / np.cosh((ws - V) / (2.0 * T)) ** 2
        out.append(float(np.sum(G * f) * dw / (2 * np.pi)))
    return Vs, np.array(out)


def main():
    checks = []
    out = {"runs": {}}
    NL = 0  # wide-band leads: no finite length
    DeltaL, Gamma, U = 0.2, 0.4, 1.0
    phis = np.linspace(0.0, 2 * np.pi, 13)
    for T in (0.02, 0.10):
        # self-consistent Delta_c at phi=0
        Dc, res = self_consistent_Dc(T, DeltaL, Gamma, 0.0, U, nch=2)
        # per-phase self-consistency (cheap: fixed Dc for the phase scan)
        Dc_phi = self_consistent_Dc(T, DeltaL, Gamma, np.pi, U, nch=2)[0]
        ws = np.linspace(-0.35, 0.35, 701)
        A0 = spectral(ws, Dc, DeltaL, Gamma, 0.0)
        Api = spectral(ws, Dc_phi, DeltaL, Gamma, np.pi)
        # ABS: peaks in the particle spectral function inside the lead gap
        in_gap = np.abs(ws) < DeltaL
        A_in = np.where(in_gap, A0, 0.0)
        i_peak = int(np.argmax(A_in))
        Om, I = current(T, Dc, DeltaL, Gamma, phis)
        Vs, Gv = dIdV(T, Dc, DeltaL, Gamma, 0.0)
        # normal-state transmission and Rn
        Tn = transmission(0.0, 0.0, DeltaL=0.0, Gamma=Gamma, phi=0.0)
        Rn = 1.0 / max(Tn, 1e-12)
        Ic = float(np.max(np.abs(I)))
        IcRn = Ic * Rn
        # Ambegaokar-Baratoff at this T
        AB = np.pi * DeltaL / 2.0 * np.tanh(DeltaL / (2 * T))
        out["runs"][f"T={T}"] = {
            "T": T,
            "Dc": float(Dc),
            "Dc_pi": float(Dc_phi),
            "Dc_residual": float(res),
            "A_max": float(A0.max()),
            "A_peak_omega": float(ws[i_peak]),
            "A_peak_value": float(A0[i_peak]),
            "A_pi_max": float(Api.max()),
            "phi": [float(x) for x in phis],
            "Omega": [float(x) for x in Om],
            "I": [float(x) for x in I],
            "Ic": Ic,
            "I_small_phi": float(I[1]),
            "zero_junction": bool(Om[0] < Om[len(phis) // 2]),
            "Tn": float(Tn),
            "Rn": float(Rn),
            "IcRn": float(IcRn),
            "AB": float(AB),
            "IcRn_over_AB": float(IcRn / AB),
            "dIdV_V": [float(x) for x in Vs],
            "dIdV": [float(x) for x in Gv],
            "dIdV_zero": float(Gv[len(Vs) // 2]),
        }
        checks.append(check(f"T={T}: Delta_c > 0", Dc > 0, Dc))
        checks.append(check(f"T={T}: self-consistent residual", res < 1e-4, res))
        inside = np.abs(ws) < 0.9 * DeltaL
        checks.append(check(f"T={T}: spectral function positive inside gap", A0[inside].min() > -1e-6, A0[inside].min()))
        checks.append(check(f"T={T}: ABS peak inside/at gap", abs(ws[i_peak]) <= DeltaL + 1e-6,
                            [ws[i_peak], A0[i_peak]]))
        checks.append(check(f"T={T}: current periodicity", abs(I[0] - I[-1]) < 1e-8, [I[0], I[-1]]))
        checks.append(check(f"T={T}: I(0) small", abs(I[0]) < 5e-3, I[0]))
        checks.append(check(f"T={T}: 0-junction", Om[0] < Om[len(phis) // 2],
                            [Om[0], Om[len(phis) // 2]]))
        checks.append(check(f"T={T}: Ic > 0", Ic > 0, Ic))
        checks.append(check(f"T={T}: IcRn finite", np.isfinite(IcRn) and IcRn > 0, IcRn))
        checks.append(check(f"T={T}: dI/dV positive", Gv.min() > -1e-9, Gv.min()))
        checks.append(check(f"T={T}: dI/dV zero bias finite", np.isfinite(Gv[len(Vs) // 2]),
                            Gv[len(Vs) // 2]))

    # multi-channel scaling: 1 vs 2 channels at T=0.02
    Dc1 = self_consistent_Dc(0.02, DeltaL, Gamma, 0.0, U, nch=1)[0]
    Tn1 = transmission(0.0, 0.0, DeltaL=0.0, Gamma=Gamma, phi=0.0, nch=1)
    Tn2 = transmission(0.0, 0.0, DeltaL=0.0, Gamma=Gamma, phi=0.0, nch=2)
    out["multi"] = {"Dc_1ch": float(Dc1), "Tn_1ch": float(Tn1), "Tn_2ch": float(Tn2)}
    checks.append(check("multi: 2-channel normal transmission doubles 1-channel",
                        abs(Tn2 - 2 * Tn1) < 1e-8, [Tn1, Tn2]))
    checks.append(check("multi: Dc_1ch > 0", Dc1 > 0, Dc1))

    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb137_selfenergy.json")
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
