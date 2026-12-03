#!/usr/bin/env python3
"""Zb114：H2+ 的 3d 极化变分（1s+3d 4 函数，椭球 O/V/T）。"""
import json, math
import numpy as np

C3D = 4 / (81 * math.sqrt(30)) * math.sqrt(5 / (16 * math.pi))

def lap1s(r):
    r = np.maximum(r, 1e-5)
    return (1 - 2 / r) * np.exp(-r) / math.sqrt(math.pi)

def lap3d(r, ct):
    r = np.maximum(r, 1e-5)
    return C3D * np.exp(-r / 3) * r * (r / 9 - 2) * (3 * ct ** 2 - 1)

def run(R):
    mu = np.linspace(1, 40, 4000); nu = np.linspace(-1, 1, 4000)
    MU, NU = np.meshgrid(mu, nu, indexing="ij")
    ra = (R / 2) * (MU + NU); rb = (R / 2) * (MU - NU)
    jac = (R ** 3 / 8) * (MU ** 2 - NU ** 2) * 2 * np.pi
    cta = (MU * NU + 1) / (MU + NU + 1e-9); ctb = (MU * NU - 1) / (MU - NU + 1e-9)
    s1 = np.exp(-ra) / math.sqrt(math.pi); s2 = np.exp(-rb) / math.sqrt(math.pi)
    d1 = C3D * ra ** 2 * np.exp(-ra / 3) * (3 * cta ** 2 - 1)
    d2 = C3D * rb ** 2 * np.exp(-rb / 3) * (3 * ctb ** 2 - 1)
    f = [s1, s2, d1, d2]
    Vp = 2 / (R * (MU + NU + 1e-9)) + 2 / (R * (MU - NU + 1e-9))
    dmu = mu[1] - mu[0]; dnu = nu[1] - nu[0]
    O = np.zeros((4, 4)); V = np.zeros((4, 4)); T = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            O[i, j] = float(np.sum(f[i] * f[j] * jac) * dmu * dnu)
            V[i, j] = -float(np.sum(f[i] * f[j] * Vp * jac) * dmu * dnu)
            rj = ra if j in (0, 2) else rb; cj = cta if j in (0, 2) else ctb
            lapf = lap1s(rj) if j in (0, 1) else lap3d(rj, cj)
            T[i, j] = -0.5 * float(np.sum(f[i] * lapf * jac) * dmu * dnu)
    H = T + V
    l, U = np.linalg.eigh(O); S = U @ np.diag(1 / np.sqrt(l)) @ U.T
    w = np.linalg.eigvalsh(S @ H @ S)
    l2, U2 = np.linalg.eigh(O[:2, :2]); S2 = U2 @ np.diag(1 / np.sqrt(l2)) @ U2.T
    w2 = np.linalg.eigvalsh(S2 @ H[:2, :2] @ S2)
    return {"E_4f": round(float(w[0]), 5), "E_2f": round(float(w2[0]), 5),
            "improve": round(float(w2[0] - w[0]), 6),
            "O11": round(float(O[0, 0]), 4), "O33": round(float(O[2, 2]), 4),
            "T33": round(float(T[2, 2]), 4), "V33": round(float(V[2, 2]), 4)}

if __name__ == "__main__":
    out = {str(R): run(R) for R in [1.4, 1.6, 1.8, 2.0]}
    with open("ZeroGPU/results/zb114_3d_polarization.json", "w") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=2, ensure_ascii=False))
