#!/usr/bin/env python3
"""浅层 QAOA 的谱夹逼检验：Var_gamma[C] vs Var_gamma[dC/dgamma]。

定理（_staging/谱夹逼与标签转移_20261212.md）：对整数频率的相位族，
  d_min^2 Var[C] <= Var[dC/dtheta] <= d_max^2 Var[C],
其中 Var[C] = sum_{d!=0}|c_d|^2 是"谱功率"（Okumura-Ohzeki 量），
Var[dC] = sum d^2|c_d|^2。本脚本在 QAOA（MaxCut）的 ladder/cycle 上直接检验：
  1) Var_gamma[C] 不是指数小（浅层无 BP 的必要条件）；
  2) 比值 r = Var[dC]/Var[C] 落在整数的 [d_min^2, d_max^2] 内（d_min>=1, d_max<=|E|）。
FAIL ＝ 若 r < 1（违反下界）或 Var[C] 随 N 指数衰减（即夹逼定理或浅层图景不成立）。
"""
import numpy as np, json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qaoa_shallow_ladder import ladder_edges, cycle_edges, cost_vals, mixer_apply, phase

def cost_at(gammas, betas, N, C):
    psi = np.ones(2**N, dtype=complex) / np.sqrt(2**N)
    for l in range(len(betas)):
        psi = phase(psi, gammas[l], C)
        psi = mixer_apply(psi, betas[l], N)
    return float(np.sum(np.abs(psi)**2 * C))

def gamma_spectrum(N, C, betas, base_gammas, l=0, grid=512):
    g = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = []
    for gv in g:
        gg = list(base_gammas); gg[l] = gv
        vals.append(cost_at(gg, betas, N, C))
    vals = np.array(vals)
    coeff = np.fft.fft(vals) / grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    p = np.abs(coeff)**2
    mask = (d != 0) & (p > 1e-14 * max(p.max(), 1e-300))
    vC = float(np.sum(p[d != 0]))                   # 含数值尾（上界安全）
    vD = float(np.sum((d[mask]**2) * p[mask]))      # 截断后（避免 FFT 尾）
    vCpos = float(np.sum(p[mask]))
    dmax = int(np.max(np.abs(d[mask]))) if np.any(mask) else 0
    return vC, vCpos, vD, dmax

def run(graph, N, p, nsamp=20, seed=0):
    rng = np.random.default_rng(seed)
    edges = ladder_edges(N//2) if graph == 'ladder' else cycle_edges(N)
    C = cost_vals(N, edges)
    ratios, vCs = [], []
    for _ in range(nsamp):
        betas = rng.uniform(0, 2*np.pi, p)
        g0 = rng.uniform(0, 2*np.pi, p)
        vC, vCp, vD, dmax = gamma_spectrum(N, C, betas, g0, l=0)
        if vCp > 1e-12:
            ratios.append(vD / vCp); vCs.append(vCp)
    return dict(graph=graph, N=N, p=p, nsamp=len(ratios),
                ratio_mean=float(np.mean(ratios)), ratio_min=float(np.min(ratios)),
                ratio_max=float(np.max(ratios)), vC_mean=float(np.mean(vCs)))

if __name__ == '__main__':
    res = []
    for graph in ['cycle', 'ladder']:
        for p in [1, 2]:
            for n in ([3,4,5,6,7,8] if graph=='cycle' else [3,4,5,6,7]):
                N = n if graph=='cycle' else 2*n
                if N > 14: continue
                r = run(graph, N, p)
                res.append(r)
                print(f"{graph:6s} N={N:2d} p={p}  Var_gamma[C]={r['vC_mean']:.3g}  "
                      f"ratio={r['ratio_mean']:.2f} [{r['ratio_min']:.2f},{r['ratio_max']:.2f}]")
    json.dump(res, open('ZeroGPU/results/qaoa_spectral_sandwich.json','w'), indent=1)
    print("saved")
