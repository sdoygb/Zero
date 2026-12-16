#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""漂移波湍流的最小模型：2D Hasegawa–Wakatani 方程的谱求解器.

方程（归一化：rho_s=c_s=1，L_n=1/kappa）：
  dt n + {phi,n} = -C(n-phi) + kappa*d_y phi + D*lap n
  dt lap phi + {phi,lap phi} = -C(n-phi) + nu*lap^2 phi
  {f,g} = d_x f d_y g - d_y f d_x g

输出：饱和通量 Gamma=<n d_y phi>、chi_eff=Gamma/kappa、sigma=chi_eff/chi_gB（chi_gB=kappa）。
FAIL 语义：本脚本不设 PASS/FAIL；输出即判定素材。
"""
import numpy as np, json, sys

N = int(sys.argv[1]) if len(sys.argv) > 1 else 96
C = float(sys.argv[2]) if len(sys.argv) > 2 else 5.0
kappa = float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
Tend = float(sys.argv[4]) if len(sys.argv) > 4 else 80.0
D = nu = 2e-3
Lx = Ly = 2*np.pi*4.0

kx = np.fft.fftfreq(N, d=Lx/N) * 2*np.pi
ky = np.fft.fftfreq(N, d=Ly/N) * 2*np.pi
KX, KY = np.meshgrid(kx, ky, indexing='ij')
K2 = KX**2 + KY**2
K2s = np.where(K2 == 0, 1.0, K2)
dealias = (np.abs(KX) <= (2/3)*np.abs(kx).max()) & (np.abs(KY) <= (2/3)*np.abs(ky).max())
dealias[0, 0] = True

rng = np.random.default_rng(0)

def jac_hat(fh, gh):
    f = np.fft.ifft2(fh).real; g = np.fft.ifft2(gh).real
    fx = np.fft.ifft2(1j*KX*fh).real; fy = np.fft.ifft2(1j*KY*fh).real
    gx = np.fft.ifft2(1j*KX*gh).real; gy = np.fft.ifft2(1j*KY*gh).real
    return np.fft.fft2(fx*gy - fy*gx) * dealias

def rhs(nh, ph):
    wh = -K2s * ph
    Jn = jac_hat(ph, nh)
    Jw = jac_hat(ph, wh)
    dn = -Jn - C*(nh - ph) - 1j*KY*kappa*ph - D*K2*nh
    dw = -Jw - C*(nh - ph) + nu*K2*K2*ph   # nu*lap(w), w=-k^2 phi -> +nu k^4 phi
    dph = dw / (-K2s)
    return dn, dph

# 初值：小噪声，n≈phi
nh = np.fft.fft2(2e-2*rng.standard_normal((N, N))) * (K2 <= 9.0)
ph = nh / (1.0 + K2s)

def step(nh, ph, dt):
    k1n, k1p = rhs(nh, ph)
    k2n, k2p = rhs(nh + 0.5*dt*k1n, ph + 0.5*dt*k1p)
    k3n, k3p = rhs(nh + 0.5*dt*k2n, ph + 0.5*dt*k2p)
    k4n, k4p = rhs(nh + dt*k3n, ph + dt*k3p)
    return (nh + dt/6*(k1n + 2*k2n + 2*k3n + k4n),
            ph + dt/6*(k1p + 2*k2p + 2*k3p + k4p))

dt = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-3
nsteps = int(Tend/dt)
Gamma_hist = []
for it in range(nsteps):
    nh, ph = step(nh, ph, dt)
    if not np.isfinite(nh).all():
        print("BLOWUP at step", it); break
    if it % 100 == 0:
        n = np.fft.ifft2(nh).real
        ph_r = np.fft.ifft2(ph).real
        dyph = np.fft.ifft2(1j*KY*ph).real
        G = -np.mean(n*dyph)
        Gamma_hist.append((it*dt, float(G)))
        if it % 2000 == 0:
            print(f"t={it*dt:7.1f}  Gamma={G:+.4e}  W={np.mean(0.5*n**2):.3e}  "
                  f"max|phi|={np.abs(ph_r).max():.3e}")

# 饱和平均（后半段）
arr = np.array(Gamma_hist)
half = arr[len(arr)//2:, 1]
G_sat = float(np.mean(half))
chi = G_sat / kappa
sigma = chi / kappa   # chi_gB = kappa
out = dict(N=N, C=C, kappa=kappa, Tend=Tend, Gamma_sat=G_sat, chi_eff=chi, sigma=sigma,
           Gamma_std=float(np.std(half)), n_samples=int(len(half)))
print("="*54)
print(f"饱和：Gamma={G_sat:+.4e}  chi_eff={chi:+.4e}  sigma={sigma:+.4e}")
print(f"涨落：std={out['Gamma_std']:.3e}  samples={out['n_samples']}")
print("="*54)
with open("ZeroGPU/results/hw_driftwave.json", "w") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print("saved")
