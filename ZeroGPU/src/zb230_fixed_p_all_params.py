#!/usr/bin/env python3
"""Zb230：固定 p 的全参数方向 —— 锚点 + 局域对易子 Lipschitz 的数值核验。

判据组（P1–P5）：
P1  beta_j 锚点：除 beta_j 外其余混入子取 pi/2 时，Var_{beta_j}[C] 等于
    相位态 M(beta)† C M(beta) 的方差（gamma_eff = gamma_1+...+gamma_j）
P2  beta_j 锚点平均：相位态 gamma 平均 H >= b_D N^2（Zb229 引理 3.4）
P3  gamma_j 锚点（j<p）：其余 beta 取 pi/2，仅留 beta_j=1.2, beta_{j+1}=0.9，
    gamma_{j+1}=0；Var_{gamma_j}[C] 等于 p=2 的 Var_{gamma_1}[C] 且 >= 2N²D²K^2 2^{-2D}
P4  固定 p 全参数：p=3 的全部 6 个方向，Var >= 0 且随 N 不衰减（记录 mean/N²）
P5  梯度下界：对每个参数方向 Var_theta[∂_theta C] >= Var_theta[C]（由 FFT 谱）
P6  Lipschitz：随机点有限差分 |∂ F_j / ∂ theta_k| / N² 有界（记录）

FAIL 语义：P1–P3、P5 为硬断言；P4/P6 数值表只作标定（不设阈值）。
"""
import sys, json, math
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, phase, mixer, SQ
from zb229_beta2_lower_bound import var_beta2_fft, bD, cD_anchor

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb230_fixed_p_all_params.json'

K_ANCHOR = math.cos(2*1.2)*math.sin(2*1.2)*math.cos(4*0.9) + math.cos(2*0.9)*math.sin(2*0.9)*math.cos(4*1.2)
K2 = K_ANCHOR**2

def next_pow2_gt(x):
    p = 1
    while p <= x:
        p *= 2
    return p

def grid_for(N, D, kind):
    if kind == 'gamma':
        return next_pow2_gt(2*N*D)
    else:
        return next_pow2_gt(4*N)

def var_param_D(N, D, C, p, kind, j, betas, gammas):
    """网格 FFT：返回 (Var, Var_grad, 平均) 对第 j 个参数（0 起）。"""
    grid = grid_for(N, D, kind)
    ts = np.linspace(0, 2*np.pi, grid, endpoint=False)
    psi0 = np.ones(2**N, dtype=complex)/SQ(2**N)
    vals = []
    for t in ts:
        bs = list(betas); gs = list(gammas)
        if kind == 'beta':
            bs[j] = t
        else:
            gs[j] = t
        s = state(psi0, bs, gs, N, C)
        vals.append(np.real(np.vdot(s, C*s)))
    vals = np.array(vals)
    c = np.fft.fft(vals)/grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    var_c = float(np.sum(np.abs(c[d != 0])**2))
    var_d = float(np.sum((d.astype(float)**2) * np.abs(c)**2))
    return var_c, var_d, float(np.mean(vals))

def phase_state_var_beta(N, D, C, gamma):
    psi0 = np.ones(2**N, dtype=complex)/SQ(2**N)
    psi = phase(psi0, gamma, C)
    grid = grid_for(N, D, 'beta')
    ts = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = []
    for t in ts:
        s = mixer(psi, t, N)
        vals.append(np.real(np.vdot(s, C*s)))
    vals = np.array(vals)
    c = np.fft.fft(vals)/grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    return float(np.sum(np.abs(c[d != 0])**2))

def phase_state_avg(N, D, C):
    grid = grid_for(N, D, 'gamma')
    gs = np.linspace(0, 2*np.pi, grid, endpoint=False)
    return float(np.mean([phase_state_var_beta(N, D, C, g) for g in gs]))

def main():
    out = {'constants': {'K_anchor': K_ANCHOR, 'K2': K2}, 'criteria': [], 'rows': [], 'lipschitz': [], 'gamma_p_scaling': []}
    crit = []
    ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    graphs = []
    for N in [4, 6, 8]:
        graphs.append(('cycle', 2, N, nx.cycle_graph(N)))
    for N in [6, 8]:
        graphs.append(('regular3', 3, N, nx.random_regular_graph(3, N, seed=7)))
    graphs.append(('K4', 3, 4, nx.complete_graph(4)))

    # P1/P2: beta anchor
    p1_ok = p2_ok = True
    for name, D, N, G in graphs:
        edges = sorted(G.edges()); C = cost_vec(N, edges)
        Hphase = phase_state_avg(N, D, C)
        if Hphase + 1e-8 < bD(D)*N*N:
            p2_ok = False
            record('P2_phase_avg', False, f'{name} N={N} H={Hphase} < {bD(D)*N*N}')
        for p in ([2, 3] if N <= 6 else [3]):
            for j in range(p):
                for _ in range(2):
                    bs = [np.pi/2]*p
                    gs = rng.uniform(0, 2*np.pi, p)
                    v, _, _ = var_param_D(N, D, C, p, 'beta', j, bs, gs)
                    geff = float(np.sum(gs[:j+1]))
                    vphase = phase_state_var_beta(N, D, C, geff)
                    if abs(v - vphase) > 1e-7*max(1, vphase):
                        p1_ok = False
                        record('P1_beta_anchor', False,
                               f'{name} p={p} j={j+1} v={v} vphase={vphase}')
                        break
                if not p1_ok:
                    break
            if not p1_ok:
                break
        if not (p1_ok and p2_ok):
            break
    if p1_ok:
        record('P1_beta_anchor', True, 'beta_j 锚点等于相位态方差（p=2,3；全部测试点）')
    if p2_ok:
        record('P2_phase_avg', True, '相位态 gamma 平均 ≥ b_D N²（全部测试图）')

    # P3: gamma_j anchor (j < p)
    p3_ok = True
    for name, D, N, G in graphs:
        edges = sorted(G.edges()); C = cost_vec(N, edges)
        for p in [2, 3, 4]:
            if N >= 8 and p == 4:
                continue
            for j in range(p-1):
                bs = [np.pi/2]*p
                bs[j] = 1.2
                bs[j+1] = 0.9
                gs = [0.0]*p
                v, _, _ = var_param_D(N, D, C, p, 'gamma', j, bs, gs)
                # 独立的 p=2 约化线路
                bs2 = [1.2, 0.9]; gs2 = [0.0, 0.0]
                v2, _, _ = var_param_D(N, D, C, 2, 'gamma', 0, bs2, gs2)
                bound = 2*N*N*D*D*K2*2**(-2*D)
                if abs(v - v2) > 1e-7*max(1, v2) or v + 1e-8 < bound:
                    p3_ok = False
                    record('P3_gamma_anchor', False,
                           f'{name} N={N} p={p} j={j+1} v={v} v2={v2} bound={bound}')
                    break
            if not p3_ok:
                break
        if not p3_ok:
            break
    if p3_ok:
        record('P3_gamma_anchor', True, 'gamma_j 锚点等于 p=2 约化方差且 ≥ 2N²D²K²2^{-2D}')

    # P3b: p=1 的 gamma_1（嵌入 p=2：beta_2=0, gamma_2=0, beta_1=pi/8）
    p3b_ok = True
    for name, D, N, G in graphs:
        edges = sorted(G.edges()); C = cost_vec(N, edges)
        v1, _, _ = var_param_D(N, D, C, 1, 'gamma', 0, [np.pi/8], [0.0])
        v2, _, _ = var_param_D(N, D, C, 2, 'gamma', 0, [np.pi/8, 0.0], [0.0, 0.0])
        bound = N*N*D*D*2**(-2*D-1)
        if abs(v1-v2) > 1e-7*max(1, v2) or v1 + 1e-8 < bound:
            p3b_ok = False
            record('P3b_p1_gamma', False, f'{name} N={N} v1={v1} v2={v2} bound={bound}')
            break
    if p3b_ok:
        record('P3b_p1_gamma', True, 'p=1 的 gamma_1 锚点（嵌入 p=2）满足 ≥ N²D²2^{-2D-1}')

    # P5 gradient variance >= cost variance + P4 scaling for p=1,3
    p5_ok = True
    for name, D, N, G in graphs:
        if name == 'K4':
            continue
        edges = sorted(G.edges()); C = cost_vec(N, edges)
        p = 3
        M = 20 if N <= 6 else 12
        for j in range(2*p):
            kind = 'beta' if j < p else 'gamma'
            idx = j % p
            vals = []
            for _ in range(M):
                bs = rng.uniform(0, 2*np.pi, p); gs = rng.uniform(0, 2*np.pi, p)
                vc, vd, _ = var_param_D(N, D, C, p, kind, idx, bs, gs)
                if vd + 1e-8 < vc:
                    p5_ok = False
                    record('P5_grad_ge_cost', False,
                           f'{name} N={N} p={p} {kind}_{idx+1} vc={vc} vd={vd}')
                    break
                vals.append(vc)
            if not p5_ok:
                break
            out['rows'].append(dict(name=name, D=D, N=N, p=p, kind=kind, idx=idx+1,
                                    mean=float(np.mean(vals)), mean_over_N2=float(np.mean(vals)/(N*N))))
        # p=1 两个方向也登记
        if N <= 8:
            for kind, idx in [('beta', 0), ('gamma', 0)]:
                M1 = M
                vals = []
                for _ in range(M1):
                    bs = rng.uniform(0, 2*np.pi, 1); gs = rng.uniform(0, 2*np.pi, 1)
                    vc, vd, _ = var_param_D(N, D, C, 1, kind, idx, bs, gs)
                    if vd + 1e-8 < vc:
                        p5_ok = False
                        record('P5_grad_ge_cost', False, f'{name} N={N} p=1 {kind} vc={vc} vd={vd}')
                        break
                    vals.append(vc)
                if not p5_ok:
                    break
                out['rows'].append(dict(name=name, D=D, N=N, p=1, kind=kind, idx=1,
                                        mean=float(np.mean(vals)),
                                        mean_over_N2=float(np.mean(vals)/(N*N))))
        if not p5_ok:
            break
    if p5_ok:
        record('P5_grad_ge_cost', True, 'p=1、p=3 全部方向 Var_grad ≥ Var_C（FFT 谱）')

    # P6 Lipschitz empirical (p=3, 3 directions)
    for name, D, N, G in graphs:
        if name != 'cycle' or N != 6:
            continue
        edges = sorted(G.edges()); C = cost_vec(N, edges)
        p = 3
        sample_b = rng.uniform(0, 2*np.pi, p)
        sample_g = rng.uniform(0, 2*np.pi, p)
        for j in range(2*p):
            kindj = 'beta' if j < p else 'gamma'
            idxj = j % p
            F0 = var_param_D(N, D, C, p, kindj, idxj, sample_b, sample_g)[0]
            for k in range(2*p):
                if k == j:
                    continue
                kindk = 'beta' if k < p else 'gamma'
                idxk = k % p
                h = 1e-4
                bp = list(sample_b); gp = list(sample_g)
                bm = list(sample_b); gm = list(sample_g)
                if kindk == 'beta':
                    bp[idxk] += h; bm[idxk] -= h
                else:
                    gp[idxk] += h; gm[idxk] -= h
                Fp = var_param_D(N, D, C, p, kindj, idxj, bp, gp)[0]
                Fm = var_param_D(N, D, C, p, kindj, idxj, bm, gm)[0]
                dF = abs(Fp-Fm)/(2*h)
                out['lipschitz'].append(dict(j=kindj, j_idx=idxj+1, k=kindk, k_idx=idxk+1,
                                             dF=dF, dF_over_N2=dF/(N*N)))

    # gamma_p scaling for p=2,3 (cycle, regular)
    for name, D, N, G in graphs:
        if name == 'K4':
            continue
        edges = sorted(G.edges()); C = cost_vec(N, edges)
        for p in [2, 3]:
            if name.startswith('regular') and p == 2:
                continue
            M = 20 if N <= 6 else 10
            vals = []
            for _ in range(M):
                bs = rng.uniform(0, 2*np.pi, p)
                gs = rng.uniform(0, 2*np.pi, p)
                # vary gamma_p (index p-1)
                vc, _, _ = var_param_D(N, D, C, p, 'gamma', p-1, bs, gs)
                vals.append(vc)
            out['gamma_p_scaling'].append(dict(name=name, D=D, N=N, p=p,
                                               mean=float(np.mean(vals)),
                                               mean_over_N2=float(np.mean(vals)/(N*N))))

    out['criteria'] = crit
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
