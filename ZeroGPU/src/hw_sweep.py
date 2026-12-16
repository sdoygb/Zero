#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""HW 饱和的数值依赖与收敛扫描（固定时间，不早停）.

用法：python3 hw_sweep.py '<json 点列表>' [输出名]
每个点：N, C, kappa, nu, Tend, dt, D（默认同 nu）
输出：ZeroGPU/results/hw_sweep.json
"""
import numpy as np, json, sys

def run(N=64, C=1.0, kappa=1.0, nu=2e-3, D=None, Tend=100.0, dt=0.004, seed=0):
    D = nu if D is None else D
    Lx = Ly = 2*np.pi*4.0
    kx = np.fft.fftfreq(N, d=Lx/N)*2*np.pi
    ky = np.fft.fftfreq(N, d=Ly/N)*2*np.pi
    KX, KY = np.meshgrid(kx, ky, indexing='ij')
    K2 = KX**2 + KY**2
    K2s = np.where(K2 == 0, 1.0, K2)
    deal = (np.abs(KX) <= (2/3)*np.abs(kx).max()) & (np.abs(KY) <= (2/3)*np.abs(ky).max())
    deal[0, 0] = True
    rng = np.random.default_rng(seed)
    nh = np.fft.fft2(1e-2*rng.standard_normal((N, N))) * (K2 <= 9.0)
    ph = nh/(1.0 + K2s)

    def jac(fh, gh):
        fx = np.fft.ifft2(1j*KX*fh).real; fy = np.fft.ifft2(1j*KY*fh).real
        gx = np.fft.ifft2(1j*KX*gh).real; gy = np.fft.ifft2(1j*KY*gh).real
        f = np.fft.ifft2(fh).real; g = np.fft.ifft2(gh).real
        return np.fft.fft2(fx*gy - fy*gx)*deal

    def rhs(nh, ph):
        wh = -K2s*ph
        dn = -jac(ph, nh) - C*(nh-ph) - 1j*KY*kappa*ph - D*K2*nh
        dw = -jac(ph, wh) - C*(nh-ph) + nu*K2*K2*ph
        return dn, dw/(-K2s)

    ng = int(Tend/dt); hist = []
    for it in range(ng):
        a1, b1 = rhs(nh, ph)
        a2, b2 = rhs(nh+0.5*dt*a1, ph+0.5*dt*b1)
        a3, b3 = rhs(nh+0.5*dt*a2, ph+0.5*dt*b2)
        a4, b4 = rhs(nh+dt*a3, ph+dt*b3)
        nh = nh+dt/6*(a1+2*a2+2*a3+a4); ph = ph+dt/6*(b1+2*b2+2*b3+b4)
        if not np.isfinite(nh).all():
            return dict(N=N, C=C, kappa=kappa, nu=nu, blowup=True, t=it*dt)
        if it % 100 == 0:
            n = np.fft.ifft2(nh).real
            dyph = np.fft.ifft2(1j*KY*ph).real
            hist.append(-np.mean(n*dyph))
    half = np.array(hist[len(hist)//2:])
    G = float(np.mean(half))
    return dict(N=N, C=C, kappa=kappa, nu=nu, Gamma=G, sigma=G/kappa**2,
                std=float(np.std(half)), blowup=False)

if __name__ == "__main__":
    pts = json.loads(sys.argv[1])
    out = []
    for p in pts:
        r = run(**p)
        out.append(r)
        print(f'N={p.get("N",64)} C={p["C"]} k={p["kappa"]} nu={p["nu"]}  '
              f'Gamma={r.get("Gamma", float("nan")):+.4e} sigma={r.get("sigma", float("nan")):+.4e}  '
              f'blowup={r["blowup"]}')
    name = sys.argv[2] if len(sys.argv) > 2 else "hw_sweep"
    with open(f"ZeroGPU/results/{name}.json", "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("saved", name)
