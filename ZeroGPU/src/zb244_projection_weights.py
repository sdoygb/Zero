#!/usr/bin/env python3
"""Zb244：固定空间维数不决定 V∞——投影权重与独立退相干项。"""
import json
import numpy as np
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb244_projection_weights.json'


def block_null_basis(Cp, Bp, t=0.731, tol=1e-7):
    a = Cp.shape[0]; m = a * a
    HC = np.kron(Cp, np.eye(a)) + np.kron(np.eye(a), Cp)
    HB = np.kron(Bp, np.eye(a)) + np.kron(np.eye(a), Bp)
    ev, V = np.linalg.eigh(HC + t * HB)
    hc = V.T @ HC @ V; hb = V.T @ HB @ V
    groups = []; cur = []
    for i, e in enumerate(ev):
        if cur and abs(e - ev[cur[0]]) > tol:
            groups.append(cur); cur = []
        cur.append(i)
    if cur:
        groups.append(cur)
    cols = []; mats = []
    for g in groups:
        for i in g:
            for j in g:
                X = np.zeros((m, m)); X[i, j] = 1.0
                Xo = V @ X @ V.T
                Y1 = hc @ X - X @ hc; Y2 = hb @ X - X @ hb
                cols.append(np.concatenate([Y1.ravel(), Y2.ravel()]))
                mats.append(Xo)
    Bmat = np.array(cols).T
    _, s, Vt = np.linalg.svd(Bmat, full_matrices=False)
    rank = int(np.sum(s > max(max(Bmat.shape) * np.finfo(float).eps * s[0], 1e-9)))
    ns = Vt[rank:].T
    return [sum(ns[i, k] * mats[i] for i in range(len(mats))) for k in range(ns.shape[1])]


def T_ind(Cp, Bp, X):
    a = Cp.shape[0]; m = a * a; I = np.eye(a)
    # single-copy C dephasing, tensor square on V⊗V operator
    ev, U = np.linalg.eigh(Cp)
    projs = []
    for e in np.unique(np.round(ev, 10)):
        idx = np.where(np.abs(ev - e) < 1e-7)[0]
        P = U[:, idx] @ U[:, idx].T
        projs.append(P)
    Y = np.zeros((m, m))
    for P in projs:
        for Q in projs:
            PP = np.kron(P, Q)
            Y += PP @ X @ PP
    # two-copy B pinching on V⊗V
    HB = np.kron(Bp, I) + np.kron(I, Bp)
    evB, UB = np.linalg.eigh(HB)
    Z = np.zeros_like(Y)
    for e in np.unique(np.round(evB, 10)):
        idx = np.where(np.abs(evB - e) < 1e-7)[0]
        P = UB[:, idx] @ UB[:, idx].T
        Z += P @ Y @ P
    return Z


def v_inf(Cp, Bp, rho0):
    a = Cp.shape[0]; m = a * a
    basis = block_null_basis(Cp, Bp)
    v0 = np.kron(rho0, rho0)
    X = np.zeros((m, m))
    for B in basis:
        c = np.trace(B.conj().T @ v0) / np.trace(B.conj().T @ B)
        X += c * B
    Cs = np.kron(Cp, Cp)
    res = max(np.linalg.norm((np.kron(Cp, np.eye(a)) + np.kron(np.eye(a), Cp)) @ X - X @ (np.kron(Cp, np.eye(a)) + np.kron(np.eye(a), Cp))),
              np.linalg.norm((np.kron(Bp, np.eye(a)) + np.kron(np.eye(a), Bp)) @ X - X @ (np.kron(Bp, np.eye(a)) + np.kron(np.eye(a), Bp))))
    val = np.trace(Cs @ (X - T_ind(Cp, Bp, X)))
    return float(val.real), len(basis), float(res)


def main():
    out = {'n6_same_dim': [], 'spin1': [], 'criteria': [], 'ok': True}

    def rec(name, cond, detail):
        nonlocal out
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            out['ok'] = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # N=6 全部 8 张条件 C 图：Lie dim 1024 ⇒ C_L ⇒ dim Fix(T)=2；V∞ 不同
    d = json.load(open('/Users/oygb/Downloads/Zero/ZeroGPU/results/zb268_lie_all_n6.json'))
    rows = d['rows']
    for r in rows:
        out['n6_same_dim'].append(dict(m=r['m'], Vinf=r['Vinf'], bound=r['bound'],
                                       ratio=r['ratio'], lie_dim=r['lie_dim']))
    vins = [r['Vinf'] for r in rows]
    spread = max(vins) - min(vins)
    print(f'N6 8 graphs: all Lie dim=1024 ⇒ Fix dim=2; Vinf min={min(vins):.6f} max={max(vins):.6f} spread={spread:.6f}')
    rec('N6_same_fixdim_2', all(r['lie_dim'] == 1024 for r in rows), 'all eight Lie dim 1024 ⇒ dim Fix=2')
    rec('N6_Vinf_spread', spread > 0.04, f'spread={spread:.6f}')

    # spin-1 抽象例子：同一 C,B，两个不同初态 ρ0；dim Fix=3 相同，V∞ 不同
    Jz = np.diag([1., 0., -1.])
    Jx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], float) / np.sqrt(2)
    e0 = np.zeros((3, 3)); e0[0, 0] = 1.0
    plus = np.ones(3) / np.sqrt(3); eplus = np.outer(plus, plus)
    for label, rho in [('rho_0', e0), ('rho_plus', eplus)]:
        val, dim, res = v_inf(Jz, Jx, rho)
        out['spin1'].append(dict(label=label, fixed_dim=dim, Vinf=val, residual=res))
        print(f'spin1 {label}: Fix dim={dim}, Vinf={val:.9f}, residual={res:.2e}', flush=True)
    s = out['spin1']
    rec('spin1_same_fixdim_3', all(x['fixed_dim'] == 3 for x in s), 'both Fix dim 3')
    rec('spin1_Vinf_distinct', abs(s[0]['Vinf'] - s[1]['Vinf']) > 0.015,
        f"difference={abs(s[0]['Vinf']-s[1]['Vinf']):.6f}")

    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', out['ok'])
    print('PASS' if out['ok'] else 'FAIL')


if __name__ == '__main__':
    main()
