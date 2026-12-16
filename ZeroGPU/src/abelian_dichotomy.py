#!/usr/bin/env python3
"""标签退化 vs 标签通用：局部/全局代价的精确二分（abelian 相位族玩具模型）。

设定：A = sum_i a_i Z_i，|psi_0> = |+>^N，H = X_S（全 X 的 Pauli 串），
C(theta) = <psi_0|e^{-i theta A} X_S e^{i theta A}|psi_0> = prod_{i in S} cos(2 a_i theta)。
精确式：C = 4^{-|S|} sum_{eps in {+-1}^S} e^{2i theta sum_{i in S} eps_i a_i}，
故 Var_theta[C] = 4^{-|S|} sum_d m_d^2 - c_0^2，m_d = #{eps: 2 sum eps_i a_i = d}。
  · 标签通用（a_i = 2^{i-1}，有理独立）：m_d in {0,1}, c_0=0 -> Var = 2^{-|S|}；
  · 标签退化（a_i = 1）：m_d = C(|S|,(|S|+d/2)/2) -> Var ~ 1/sqrt(pi|S|)，多项式。

判据组：
  P1  通用标签、局部串：Var = 2^{-|S|}（|S|=2 时 0.25），与 N 无关
  P2  通用标签、全局串：Var = 2^{-N}（指数）
  P3  退化标签、局部串：Var = 1/8
  P4  退化标签、全局串：Var = C(2N,N)/4^N - [N even] C(N,N/2)^2/4^N（多项式，~1/sqrt(piN)）
FAIL ＝ 若 P2 不成立（即通用标签全局串不指数抑制）或 P4 出现指数抑制。
"""
import numpy as np, json
from math import comb

def var_grid(a, S, grid=1<<15):
    th = np.linspace(0, 2*np.pi, grid, endpoint=False)
    C = np.prod([np.cos(2*th*a[i]) for i in S], axis=0)
    return float(C.var())

def pred_generic(S):
    return 2.0**-len(S)

def pred_degenerate(S):
    n = len(S)
    ms = comb(2*n, n) / 4**n
    mean = comb(n, n//2) / 2**n if n % 2 == 0 else 0.0
    return ms - mean**2

if __name__ == '__main__':
    rows = []
    for N in [4, 6, 8, 10, 12]:
        a_gen = [2.0**i for i in range(N)]
        a_deg = [1]*N
        row = dict(N=N, generic={}, degenerate={})
        for name, a, pred in [('local', a_gen, pred_generic([0,1])),
                              ('glob', a_gen, pred_generic(list(range(N))))]:
            S = [0,1] if name=='local' else list(range(N))
            v = var_grid(a, S)
            row['generic'][name] = dict(var=v, pred=pred)
            print(f"N={N:2d} generic {name}: Var={v:.6g} pred={pred:.6g}")
        for name in ['local','glob']:
            S = [0,1] if name=='local' else list(range(N))
            v = var_grid(a_deg, S)
            pred = pred_degenerate(S)
            row['degenerate'][name] = dict(var=v, pred=pred)
            print(f"N={N:2d} degenerate {name}: Var={v:.6g} pred={pred:.6g}")
        rows.append(row)
    json.dump(rows, open('ZeroGPU/results/abelian_dichotomy.json','w'), indent=1)
    print('saved')
