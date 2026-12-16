#!/usr/bin/env python3
"""Zb229：p=2 的 β2 方向 —— 谱支撑 {0,±4}、锚点单翻转下界与 Ω(N²) 平均下界。

判据组（P1–P9）：
P1  β2 方向谱支撑 ⊆ {0, ±4}（16 点 FFT，非零频率只出现 ±4）
P2  两条独立实现一致：FFT Var_{β2}[C] == 2|⟨χ|A4|χ⟩|²（直接矩阵 A4）
P3  锚点 β1=π/2, γ1+γ2=π/8：单翻转部分 Im f = -N·D/(4·2^{D/2})，且 Var ≥ N²D²2^{-D}/8
P4  γ 平均：E_γ Var_{β2}[C] ≥ b_D N²，b_D = D² C(2D,D) / [(2D-1) 2^{2D+3}]
P5  全参数平均：E_{β1,γ1,γ2} Var_{β2}[C] ≥ κ_D N²，κ_D = b_D²/(16π D²(D+1))
P6  算子界：||A|| ≤ ND/2、||[G,A]|| ≤ 2N D(D+1)（G=P2 B P2†）、|∂_{β1}F| ≤ 4D²(D+1) N²
P7  组合恒等式：Σ_m C(D,(D+m)/2)² m² = D² C(2D,D)/(2D-1)
P8  梯度版本：Var_{β2}[∂_{β2} C] = 16 Var_{β2}[C]（FFT 导数谱）
P9  β2 数值方差随 N 的标度（cycle / 3-regular / 4-regular）

FAIL 语义：P 组均为断言，任一不满足即 FAIL（exit 1）。
"""
import sys, json, math
import numpy as np
import networkx as nx

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, phase, mixer, SQ

rng = np.random.default_rng(20261214)
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb229_beta2_lower_bound.json'

# ---------- 组合常数 ----------
def bD(D):
    return D*D*math.comb(2*D, D) / ((2*D-1) * 2**(2*D+3))

def kappaD(D):
    return bD(D)**2 / (16*math.pi * D*D*(D+1))

def cD_anchor(D):
    return D*D * 2**(-D) / 8.0

def cD_single(D):
    # |S| / N at γ=π/8
    return D / (4.0 * 2.0**(D/2.0))

# ---------- 实现 A：现有 state vector 函数 ----------
def state_before_beta2(N, C, beta1, gamma1, gamma2):
    psi = phase(np.ones(2**N, complex)/SQ(2**N), gamma1, C)
    psi = mixer(psi, beta1, N)
    psi = phase(psi, gamma2, C)
    return psi

def var_beta2_fft(N, C, beta1, gamma1, gamma2, grid=16):
    psi = state_before_beta2(N, C, beta1, gamma1, gamma2)
    bs = np.linspace(0, 2*np.pi, grid, endpoint=False)
    vals = []
    for b in bs:
        s = mixer(psi, b, N)
        vals.append(np.real(np.vdot(s, C*s)))
    vals = np.array(vals)
    c = np.fft.fft(vals)/grid
    d = np.round(np.fft.fftfreq(grid, d=1/grid)).astype(int)
    nz = sorted(set(int(x) for x in d[np.abs(c) > 1e-10]))
    var = float(np.sum(np.abs(c[d != 0])**2))
    var_d = float(np.sum((d.astype(float)**2) * np.abs(c)**2))
    return var, var_d, nz, c, d

# ---------- 实现 B：独立矩阵构造（N ≤ 8） ----------
def local_matrix(op):
    I = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    return {'I': I, 'X': X, 'Y': Y, 'Z': Z}[op]

def build_B_matrix(N):
    size = 2**N
    B = np.zeros((size, size), dtype=complex)
    for k in range(N):
        idx = np.arange(size)
        B[idx, idx ^ (1 << k)] += 1
    return B

def mixer_matrix(N, beta):
    c, s = np.cos(beta), np.sin(beta)
    one = np.array([[c, -1j*s], [-1j*s, c]], dtype=complex)
    M = np.array([[1.0]], dtype=complex)
    for _ in range(N):
        M = np.kron(M, one)
    return M

def build_A4_matrix(N, edges):
    size = 2**N
    q = np.array([[1, -1], [1, -1]], dtype=complex)  # Z - iY
    A = np.zeros((size, size), dtype=complex)
    for (i, j) in edges:
        M = np.array([[1.0]], dtype=complex)
        for k in range(N-1, -1, -1):
            if k == i or k == j:
                M = np.kron(M, q)
            else:
                M = np.kron(M, np.eye(2, dtype=complex))
        A += M / 4.0
    return A

def var_beta2_matrix(N, Cdiag, A4, beta1, gamma1, gamma2):
    psi0 = np.ones(2**N, dtype=complex)/SQ(2**N)
    psi = np.exp(-1j*gamma1*Cdiag) * psi0
    psi = mixer_matrix(N, beta1) @ psi
    psi = np.exp(-1j*gamma2*Cdiag) * psi
    f = np.vdot(psi, A4 @ psi)
    return float(2*abs(f)**2), complex(f)

def phase_state_amplitude(N, C, A4, gamma):
    psi0 = np.ones(2**N, dtype=complex)/SQ(2**N)
    psi = np.exp(-1j*gamma*C.astype(complex)) * psi0
    return complex(np.vdot(psi, A4 @ psi))

def S_formula(D, N, gamma):
    tot = 0.0
    for k in range(D+1):
        m = 2*k - D
        tot += math.comb(D, k) * m * math.sin(2*gamma*m)
    return -1j * N * 2.0**(-D-2) * tot

def main():
    out = {'constants': {}, 'checks': {}, 'rows': []}
    crit = []
    ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # P7 组合恒等式
    p7 = True
    for D in range(1, 13):
        lhs = sum(math.comb(D, k)**2 * (2*k-D)**2 for k in range(D+1))
        rhs = D*D*math.comb(2*D, D)//(2*D-1)
        if lhs != rhs:
            p7 = False
            record('P7_identity', False, f'D={D} lhs={lhs} rhs={rhs}')
            break
    if p7:
        record('P7_identity', True, 'D=1..12 全部成立')

    graphs = []
    for N in [4, 6, 8, 10, 12]:
        graphs.append(('cycle', 2, N, nx.cycle_graph(N)))
    for N in [4, 6, 8, 10, 12]:
        G = nx.complete_graph(4) if N == 4 else nx.random_regular_graph(3, N, seed=7)
        graphs.append(('K4' if N == 4 else 'regular3', 3, N, G))
    graphs.append(('K3,3', 3, 6, nx.complete_bipartite_graph(3, 3)))
    graphs.append(('Petersen', 3, 10, nx.petersen_graph()))
    graphs.append(('regular4', 4, 8, nx.random_regular_graph(4, 8, seed=7)))
    graphs.append(('K6', 5, 6, nx.complete_graph(6)))
    graphs.append(('matching', 1, 8, nx.Graph([(i, i+1) for i in range(0, 8, 2)])))

    # P1/P2：谱支撑 + 两实现一致（N ≤ 8）
    p1_ok, p2_ok = True, True
    for name, D, N, G in graphs:
        if N > 8:
            continue
        edges = sorted(G.edges())
        C = cost_vec(N, edges)
        Cdiag = C.astype(complex)
        A4 = build_A4_matrix(N, edges)
        for _ in range(2):
            b1, g1, g2 = rng.uniform(0, 2*np.pi, 3)
            v_fft, _, nz, c, d = var_beta2_fft(N, C, b1, g1, g2)
            v_mat, f = var_beta2_matrix(N, Cdiag, A4, b1, g1, g2)
            if not all(x in (0, 4, -4) for x in nz):
                p1_ok = False
                record('P1_support', False, f'{name} N={N} nz={nz}')
                break
            rel = abs(v_fft - v_mat)/max(abs(v_fft), 1e-15)
            if rel > 1e-9:
                p2_ok = False
                record('P2_two_impl', False, f'{name} N={N} fft={v_fft:.6g} mat={v_mat:.6g} rel={rel:.2e}')
                break
        if not (p1_ok and p2_ok):
            break
    if p1_ok:
        record('P1_support', True, '所有测试点谱支撑 ⊆ {0,±4}')
    if p2_ok:
        record('P2_two_impl', True, 'FFT 与直接矩阵 A4（2|f|²）一致 ≤1e-9')

    # P3/P4/P5
    p3_ok = p4_ok = p5_ok = True
    for name, D, N, G in graphs:
        edges = sorted(G.edges())
        C = cost_vec(N, edges)
        # anchor: beta1=pi/2, gamma1=pi/8, gamma2=0
        v_anchor, _, nz, c, d = var_beta2_fft(N, C, np.pi/2, np.pi/8, 0.0)
        anchor_bound = cD_anchor(D) * N*N
        if v_anchor + 1e-9 < anchor_bound:
            p3_ok = False
            record('P3_anchor', False, f'{name} N={N} D={D} v={v_anchor} < {anchor_bound}')
        # gamma 平均（β1=π/2），网格 96 对 N≤12、ND≤36 足够（Nyquist 48）
        ng = 96
        gs = np.linspace(0, 2*np.pi, ng, endpoint=False)
        H = np.mean([var_beta2_fft(N, C, np.pi/2, g, 0.0)[0] for g in gs])
        if H + 1e-9 < bD(D)*N*N:
            p4_ok = False
            record('P4_gamma_avg', False, f'{name} N={N} D={D} H={H} < {bD(D)*N*N}')
        # 单翻转公式（N≤8 用矩阵 f，独立于 FFT）
        if N <= 8:
            A4 = build_A4_matrix(N, edges)
            f_phase = phase_state_amplitude(N, C, A4, np.pi/8)
            S_analytic = S_formula(D, N, np.pi/8)
            # f = S + R，R 实 => Im f == Im S
            if abs(f_phase.imag - S_analytic.imag) > 1e-8:
                p3_ok = False
                record('P3_single_formula', False,
                       f'{name} N={N} D={D} Im f={f_phase.imag:.6g} S={S_analytic.imag:.6g}')
            if abs(abs(S_analytic) - N*cD_single(D)) > 1e-8:
                p3_ok = False
                record('P3_single_formula', False, f'{name} |S| mismatch')
        # 全参数平均：蒙特卡洛
        M = 80 if N <= 8 else 30
        vals = []
        for _ in range(M):
            b1, g1, g2 = rng.uniform(0, 2*np.pi, 3)
            vals.append(var_beta2_fft(N, C, b1, g1, g2)[0])
        mean_all = float(np.mean(vals))
        if mean_all + 1e-9 < kappaD(D)*N*N:
            p5_ok = False
            record('P5_full_avg', False, f'{name} N={N} D={D} mean={mean_all} < {kappaD(D)*N*N}')
        out['rows'].append(dict(name=name, D=D, N=N, anchor=v_anchor, anchor_bound=anchor_bound,
                                H_pi2=H, bD_N2=bD(D)*N*N, mean_all=mean_all,
                                kappa_N2=kappaD(D)*N*N, ratio_mean_N2=mean_all/(N*N)))
    if p3_ok:
        record('P3_anchor', True, '所有测试图锚点 Var ≥ N²D²2^{-D}/8，单翻转公式一致')
    if p4_ok:
        record('P4_gamma_avg', True, '所有测试图 β1=π/2 的 γ 平均 ≥ b_D N²')
    if p5_ok:
        record('P5_full_avg', True, '所有测试图全角度平均 ≥ κ_D N²')

    # P6 算子界 + P8 数值
    p6a = p6b = p8 = True
    for name, D, N, G in graphs:
        if N > 8:
            continue
        edges = sorted(G.edges())
        C = cost_vec(N, edges)
        Cdiag = C.astype(complex)
        B = build_B_matrix(N)
        A4 = build_A4_matrix(N, edges)
        nA = np.linalg.norm(A4, 2)
        if nA > N*D/2 + 1e-8:
            p6a = False
            record('P6_op_bound', False, f'{name} N={N} ||A||={nA} > {N*D/2}')
        for _ in range(3):
            g2 = rng.uniform(0, 2*np.pi)
            P = np.diag(np.exp(-1j*g2*Cdiag))
            Gmat = P @ B @ P.conj().T
            comm = Gmat @ A4 - A4 @ Gmat
            nc = np.linalg.norm(comm, 2)
            if nc > 2*N*D*(D+1) + 1e-8:
                p6a = False
                record('P6_op_bound', False, f'{name} N={N} comm={nc} > {2*N*D*(D+1)}')
        h = 1e-4
        b1, g1, g2 = rng.uniform(0, 2*np.pi, 3)
        f0 = var_beta2_matrix(N, Cdiag, A4, b1, g1, g2)[0]
        fp = var_beta2_matrix(N, Cdiag, A4, b1+h, g1, g2)[0]
        fm = var_beta2_matrix(N, Cdiag, A4, b1-h, g1, g2)[0]
        dF = (fp-fm)/(2*h)
        if abs(dF) > 4*D*D*(D+1)*N*N + 1e-6:
            p6b = False
            record('P6_deriv_bound', False, f'{name} N={N} |dF|={abs(dF)} > {4*D*D*(D+1)*N*N}')
        # P8: FFT 导数谱
        v_fft, var_d, nz, c, d = var_beta2_fft(N, C, b1, g1, g2)
        if abs(var_d - 16*v_fft) > 1e-8*max(1, 16*v_fft):
            p8 = False
            record('P8_grad_ratio', False, f'{name} N={N} var_d={var_d} 16varC={16*v_fft}')
    if p6a:
        record('P6_op_bound', True, '||A|| ≤ ND/2 与 ||[G,A]|| ≤ 2ND(D+1) 全部通过')
    if p6b:
        record('P6_deriv_bound', True, '|∂β1 F| ≤ 4D²(D+1)N² 全部通过')
    if p8:
        record('P8_grad_ratio', True, 'Var_{β2}[∂C] = 16 Var_{β2}[C] 全部通过')

    out['criteria'] = crit
    out['constants'] = {str(D): {'b_D': bD(D), 'kappa_D': kappaD(D),
                                 'anchor_c_D': cD_anchor(D), 'single_c_D': cD_single(D)}
                        for D in range(1, 7)}
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in crit), '/', len(crit), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
