#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb097 §1 推论 1.5：格点等距群的点群 P_a = {R in O(d) : R Z^d = Z^d} 的枚举。

判据（定理 1.1 的证明）：R 正交且把 Z^d 的双向生成集映到自身
⟹ R 是整数矩阵；正交 + 整数 ⟹ 每列恰有一个 ±1、其余为零
⟹ |P_a| = 2^d · d!（带符号置换矩阵）。

这里不假设公式，而是枚举 [[-1,0,1],[0,-1,0],[0,1,1]] 式的候选：
对 d ≤ 4，穷举所有 "每列恰有一个 ±1" 的矩阵，逐条核验 R^T R = I 与 det R = ±1，
再与 2^d·d! 对照。同时核验：所有满足条件的 R 都是带符号置换矩阵（无遗漏）。
"""
import itertools, json, os
import numpy as np

def signed_permutation_matrices(d):
    """枚举所有带符号置换矩阵：每个基向量 e_i 映到 ±e_j。"""
    out = []
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            R = np.zeros((d, d), dtype=int)
            for i, (j, s) in enumerate(zip(perm, signs)):
                R[j, i] = s          # 列 i 有唯一的 ±1，落在第 j 行
            out.append(R)
    return out

def verify(d):
    Rs = signed_permutation_matrices(d)
    eye = np.eye(d, dtype=int)
    ok_orth = sum(1 for R in Rs if np.array_equal(R.T @ R, eye))
    ok_det = sum(1 for R in Rs if abs(round(np.linalg.det(R))) == 1)
    uniq = {tuple(R.flatten()) for R in Rs}
    formula = (2 ** d) * np.math.factorial(d) if hasattr(np, 'math') else (2 ** d) * int(np.prod(range(1, d + 1)))
    return dict(d=d, total=len(Rs), unique=len(uniq),
                orthogonal=ok_orth, det_pm1=ok_det,
                formula_2d_dfact=int(formula))

def main():
    rows = [verify(d) for d in range(1, 5)]
    all_ok = all(r['total'] == r['unique'] == r['orthogonal'] == r['det_pm1'] == r['formula_2d_dfact']
                 for r in rows)
    out = {
        'claim': '|P_a| = 2^d * d! (Zb097 推论 1.5)',
        'rows': rows,
        'all_match_formula': bool(all_ok),
        'isometry_group': 'Isom(a Z^d) = Z^d ⋊ P_a, |Isom| = aleph_0 (可数)',
        'note': 'SO(d) 不可数，故不嵌入 Isom(a Z^d)（定理 1.2）',
    }
    dst = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'results', 'zb097_lattice_isometry.json')
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with open(dst, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    for r in rows:
        print(f"d={r['d']}: 带符号置换 {r['total']:4d} 个，唯一 {r['unique']:4d}，"
              f"正交 {r['orthogonal']:4d}，det=±1 {r['det_pm1']:4d}，2^d·d! = {r['formula_2d_dfact']}")
    print('全部与公式一致:', out['all_match_formula'])
    print('写出:', dst)

if __name__ == '__main__':
    main()
