#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""HW 参数扫描：C x kappa，测饱和输运与 sigma.

复用 hw_driftwave 的谱求解器（同文件核心），每个点跑固定时间后取后半段平均。
输出：ZeroGPU/results/hw_scan.json
"""
import numpy as np, json, math, sys

N = 64
Lx = Ly = 2*np.pi*4.0
kx = np.fft.fftfreq(N, d=Lx/N)*2*np.pi
ky = np.fft.fftfreq(N, d=Ly/N)*2*np.pi
KX, KY = np.meshgrid(kx, ky, indexing='ij')
K2 = KX**2 + KY**2
K2s = np.where(K2 == 0, 1.0, K2)
dealias = (np.abs(KX) <= (2/3)*np.abs(kx).max()) & (np.abs(KY) <= (2/3)*np.abs(ky).max())
dealias[0, 0] = True
D = nu = 2e-3
dt = 0.004

def run(C, kappa, Tend=400.0, seed=0):
    rng = np.random.default_rng(seed)
    nh = np.fft.fft2(1e-2*rng.standard_normal((N, N))) * (K2 <= 9.0)
    ph = nh/(1.0 + K2s)

    def jac(fh, gh):
        f = np.fft.ifft2(fh).real; g = np.fft.ifft2(gh).real
        fx = np.fft.ifft2(1j*KX*fh).real; fy = np.fft.ifft2(1j*KY*fh).real
        gx = np.fft.ifft2(1j*KX*gh).real; gy = np.fft.ifft2(1j*KY*gh).real
        return np.fft.fft2(fx*gy - fy*gx)*dealias

    def rhs(nh, ph):
        wh = -K2s*ph
        dn = -jac(ph, nh) - C*(nh-ph) - 1j*KY*kappa*ph - D*K2*nh
        dw = -jac(ph, wh) - C*(nh-ph) + nu*K2*K2*ph
        return dn, dw/(-K2s)

    def step(nh, ph):
        a1, b1 = rhs(nh, ph)
        a2, b2 = rhs(nh+0.5*dt*a1, ph+0.5*dt*b1)
        a3, b3 = rhs(nh+0.5*dt*a2, ph+0.5*dt*b2)
        a4, b4 = rhs(nh+dt*a3, ph+dt*b3)
        return nh+dt/6*(a1+2*a2+2*a3+a4), ph+dt/6*(b1+2*b2+2*b3+b4)

    ng = int(Tend/dt); hist = []
    win = []          # 最近 4 个诊断点的均值，用于早停
    for it in range(ng):
        nh, ph = step(nh, ph)
        if not np.isfinite(nh).all():
            return dict(C=C, kappa=kappa, blowup=True, t=it*dt)
        if it % 100 == 0:
            n = np.fft.ifft2(nh).real
            dyph = np.fft.ifft2(1j*KY*ph).real
            hist.append(-np.mean(n*dyph))
            if len(hist) >= 8:
                m_now = float(np.mean(hist[-4:])); m_old = float(np.mean(hist[-8:-4]))
                if abs(m_now - m_old) < 0.05*max(abs(m_now), 1e-12):
                    break
    half = np.array(hist[-max(4, len(hist)//3):])
    G = float(np.mean(half))
    return dict(C=C, kappa=kappa, Gamma=G, chi_eff=G/kappa, sigma=G/kappa**2,
                std=float(np.std(half)), blowup=False)

pts = [(0.5, 1.0), (1.0, 1.0), (2.0, 1.0), (1.0, 0.5), (1.0, 2.0), (5.0, 1.0)]
out = []
for C, k in pts:
    r = run(C, k)
    out.append(r)
    print(f"C={C:4.1f} kappa={k:3.1f}  Gamma={r.get('Gamma', float('nan')):+.4e}  "
          f"sigma={r.get('sigma', float('nan')):+.4e}  blowup={r['blowup']}")

with open("ZeroGPU/results/hw_scan.json", "w") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print("saved")
