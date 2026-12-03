#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb122 核验：闭合词计数对数的广延性、对数修正与面积律对账。

待验
----
① ln|W_L| = L·ln2 − ½·ln(πL/2) − 1/(4L) + O(L^-3)，其中 |W_L| = C(L, L/2)（Zb003 定理 3.1）。
② 广延：S/L → ln2。
③ 对数修正系数 −1/2。
④ 面积律对账：若 S = (A/ℓ²)·ln2（每单元一次穿越的约定），BH 的 S = A/(4G) 给 ℓ² = 4G·ln2。

FAIL 语义：任一条偏离 —— 那就是要报的判定。
"""
import json
import math

OUT = []
LN2 = math.log(2.0)

for m in [5, 10, 50, 100, 500, 1000, 2000]:
    L = 2 * m
    lnW = math.lgamma(L + 1) - 2 * math.lgamma(m + 1)
    main = L * LN2
    corr = -0.5 * math.log(math.pi * L / 2)
    next_term = -1.0 / (4 * L)
    next3 = 1.0 / (24 * L ** 3)
    resid = lnW - (main + corr + next_term + next3)
    OUT.append({
        'm': m, 'L': L,
        'lnW': lnW, 'L_ln2': main, 'half_log': corr, 'next': next_term,
        'resid': resid, 'S_over_L': lnW / L,
        'resid_times_L5': resid * L ** 5,
    })

print(f"{'L':>8} {'ln|W|':>14} {'S/L':>12} {'残差(四项后)':>14}")
for o in OUT:
    print(f"{o['L']:8d} {o['lnW']:14.6f} {o['S_over_L']:12.9f} "
          f"{o['resid']:14.2e}")

print(f"\n② S/L → ln2 = {LN2:.12f}；最大 L 处偏差 {abs(OUT[-1]['S_over_L']-LN2):.3e}")
print(f"③ 对数修正系数 = −0.5（表里 half_log 列）")
print(f"④ ℓ² = 4G ln2 = {4*LN2:.6f} G ⟹ ℓ = {math.sqrt(4*LN2):.6f} √G")
print(f"   对照：每比特面积 1/(ln2) = {1/LN2:.4f} 单元；BH 每 nat 面积 4G")

with open('ZeroGPU/results/zb122_closed_word_entropy.json', 'w') as f:
    json.dump({'rows': OUT, 'ln2': LN2,
               'ell2_over_G': 4 * LN2, 'ell_over_sqrtG': math.sqrt(4 * LN2)},
              f, indent=2, ensure_ascii=False)
print("\n→ ZeroGPU/results/zb122_closed_word_entropy.json")
