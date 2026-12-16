#!/usr/bin/env python3
"""C3 一般化：任意乘积初态 + 一般 Pauli 串（含 X/Y/Z）+ 有理独立标签。

定理：A = sum_i λ_i Z_i（λ_i 有理独立，取 2^{i-1}），|ψ_0> = ⊗|v_i> 乘积态，
P = ⊗_{i∈S} P_i（P_i ∈ {X,Y,Z}），C(θ) = <ψ_0|e^{-iθA} P e^{iθA}|ψ_0>。
则 Var_θ[C] = Π_{i∈S} E_i - Π_{i∈S} z_i²，
  其中 P_i=X/Y: E_i = (⟨X_i⟩²+⟨Y_i⟩²)/2, z_i=0；
       P_i=Z:   E_i = ⟨Z_i⟩², z_i=⟨Z_i⟩。
推论：含任一 X/Y 因子时 Var = Π E_i；全 Z 串 Var = 0；
      局部支撑 s 的项 Var ≥ (min_i E_i)^s；全局支撑 n 的项 Var = Π E_i（指数小，若 E_i<1）。

判据组：
  P1  随机乘积态 + 随机 Pauli 串：Var（网格）与公式一致（相对差 < 1e-9）
  P2  全 Z 串：Var = 0（精确）
  P3  和 H = Σ_k c_k P_k（不交支撑）：Var = Σ_k c_k² Var_k
FAIL ＝ 若 P1 或 P2 不成立（即一般化 C3 的显式常数式不成立）。
"""
import numpy as np, json

def local_factors(N, lambdas, states, S, ops):
    """返回每个因子的 (u, w, z) 与 E_i, z_i"""
    u = np.sin(states[:,0])*np.cos(states[:,1])   # <X>
    w = np.sin(states[:,0])*np.sin(states[:,1])   # <Y>
    z = np.cos(states[:,0])                        # <Z>
    Es, zs = [], []
    for i in S:
        if ops[i] == 'Z':
            Es.append(z[i]**2); zs.append(z[i])
        else:
            Es.append((u[i]**2 + w[i]**2)/2); zs.append(0.0)
    return Es, zs

def C_grid(N, lambdas, states, S, ops, grid=4096):
    th = np.linspace(0, 2*np.pi, grid, endpoint=False)
    a = np.sin(states[:,0])*np.cos(states[:,1])
    b = np.sin(states[:,0])*np.sin(states[:,1])
    c = np.cos(states[:,0])
    C = np.ones_like(th)
    for i in S:
        if ops[i] == 'X':
            C = C * (a[i]*np.cos(2*lambdas[i]*th) + b[i]*np.sin(2*lambdas[i]*th))
        elif ops[i] == 'Y':
            C = C * (b[i]*np.cos(2*lambdas[i]*th) - a[i]*np.sin(2*lambdas[i]*th))
        else:
            C = C * c[i]
    return C

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    rows = []
    ok = True
    for N in [4, 6, 8]:
        lambdas = 2.0**np.arange(N)
        for trial in range(5):
            states = np.stack([rng.uniform(0,np.pi,N), rng.uniform(0,2*np.pi,N)], axis=1)
            # random Pauli string with random support and random ops (at least one X/Y)
            s = rng.integers(1, N+1)
            S = [int(x) for x in rng.choice(N, size=s, replace=False)]
            ops = {i: rng.choice(['X','Y','Z']) for i in S}
            if all(ops[i]=='Z' for i in S):
                ops[S[0]] = 'X'
            Cv = C_grid(N, lambdas, states, S, ops)
            v = float(Cv.var())
            Es, zs = local_factors(N, lambdas, states, S, ops)
            pred = float(np.prod(Es) - np.prod(zs))
            rel = abs(v-pred)/max(abs(pred),1e-300) if abs(pred)>1e-14 else abs(v-pred)
            rows.append(dict(N=N, trial=trial, S=S, ops={str(k):ops[k] for k in S}, var=v, pred=pred, rel=rel))
            if rel > 1e-9: ok = False
            print(f"N={N} trial={trial} |S|={len(S)} Var={v:.6g} pred={pred:.6g} rel={rel:.1e}")
    # P2: all-Z string
    for N in [4,6,8]:
        lambdas = 2.0**np.arange(N)
        states = np.stack([rng.uniform(0,np.pi,N), rng.uniform(0,2*np.pi,N)], axis=1)
        S = list(range(N)); ops = {i:'Z' for i in S}
        Cv = C_grid(N, lambdas, states, S, ops)
        v = float(Cv.var())
        rows.append(dict(N=N, allZ=True, var=v))
        if abs(v) > 1e-12: ok = False
        print(f"N={N} all-Z Var={v:.2e}")
    json.dump(rows, open('ZeroGPU/results/c3_general_pauli.json','w'), indent=1)
    print('ALL PASS' if ok else 'SOME FAIL')
