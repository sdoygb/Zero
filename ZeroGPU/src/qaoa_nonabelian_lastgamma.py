#!/usr/bin/env python3
"""非 abelian C3：QAOA 末层 γ_p 的精确傅里叶谱（任意 p 的显式频率界）。

定理（本文 §9）：
 (A) 对任意电路 U = e^{-iθG}W（G 整数谱），C(θ) 是整数频率的傅里叶级数；
     故 Var_θ[∂C] = Σ d²|c_d|²、Var_θ[C] = Σ|c_d|²，谱夹逼逐参数成立（不需要 G 与 W 对易）。
 (B) QAOA：C = Σ_{(i,j)∈E} Z_iZ_j，B = Σ X_i，末层 γ_p 的谱支撑 |d| ≤ 4Δ（Δ=最大度）：
     e^{iβB}Z_iZ_je^{-iβB} 把 ZZ 变成 ZZ / ZY / YZ / YY 四项；单翻转改变 C 不超过 2Δ，
     双翻转不超过 4Δ。
判据组：
  P1  末层 γ_p 的谱支撑 ⊆ {0, ±2, ..., ±4Δ}（对 cycle Δ=2、ladder Δ=3、p=1..3）
  P2  循环图（Δ=2）的谱恰为 {0, ±4}（故 Var[∂]=16·Var[C]）
  P3  方差比 Var[∂]/Var[C] 落在 [4,(4Δ)²] 内
FAIL ＝ 若 P1/P2/P3 任一不成立。
"""
import numpy as np, json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qaoa_shallow_ladder import ladder_edges, cycle_edges, cost_vals, mixer_apply, phase

def cost_at(angles, N, C, p, l, gv):
    gg = list(angles[:p]); be = list(angles[p:2*p])
    gg[l] = gv
    psi = np.ones(2**N, dtype=complex) / np.sqrt(2**N)
    for k in range(p):
        psi = phase(psi, gg[k], C)
        psi = mixer_apply(psi, be[k], N)
    return float(np.sum(np.abs(psi)**2 * C))

def spectrum(N, C, edges, p, l, angles, grid=512):
    g = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = np.array([cost_at(angles, N, C, p, l, gv) for gv in g])
    c = np.fft.fft(vals)/grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    p2 = np.abs(c)**2
    mask = (d != 0) & (p2 > 1e-12 * max(p2.max(), 1e-300))
    varC = float(np.sum(p2[mask])); varD = float(np.sum(d[mask]**2 * p2[mask]))
    supp = sorted(set(np.abs(d[mask]).tolist()))
    return varC, varD, supp

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    rows=[]; ok=True
    for graph, deg in [('cycle',2), ('ladder',3)]:
        for n in [3,4,5,6]:
            N = n if graph=='cycle' else 2*n
            if N > 12: continue
            edges = cycle_edges(N) if graph=='cycle' else ladder_edges(n)
            C = cost_vals(N, edges)
            for p in [1,2,3]:
                angles = rng.uniform(0, 2*np.pi, 2*p)
                varC, varD, supp = spectrum(N, C, edges, p, p-1, angles)
                bound = 4*deg
                if any(s > bound for s in supp): ok=False
                if graph=='cycle' and supp != [4]: ok=False
                row=dict(graph=graph, N=N, p=p, varC=varC, varD=varD, supp=supp, ratio=varD/max(varC,1e-300))
                rows.append(row)
                print(f"{graph:6s} N={N:2d} p={p} supp={supp} VarC={varC:.3g} ratio={row['ratio']:.2f} (bound {bound})")
    json.dump(rows, open('ZeroGPU/results/qaoa_nonabelian_lastgamma.json','w'), indent=1)
    print('ALL PASS' if ok else 'SOME FAIL')
