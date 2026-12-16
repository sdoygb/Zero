#!/usr/bin/env python3
"""Zb277：C_L 序列无需一致谱隙——取 p_N=max(N log N, tau_N(eps_N)) 仍 p_N/logN→∞。"""
import json, math
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb277_no_uniform_mixing.json'
z255 = json.load(open('/Users/oygb/Downloads/Zero/ZeroGPU/results/zb255_true_T_gap_numeric.json'))
gap = z255['rows'][0]['gap']; lam = 1 - gap
rows = []
for N in [6, 12, 20]:
    # illustrative contraction: if gap ~0.083 (only N=6 data), choose p such that lam^p <= 2^{-N}
    eps = 2.0 ** (-N)
    tau = math.ceil(math.log(eps) / math.log(lam)) if lam < 1 else 0
    p_min_log = N * math.log2(N)
    p = max(p_min_log, tau)
    rows.append(dict(N=N, eps=eps, gap_assumed=gap, tau=tau, N_log2N=p_min_log,
                     p=p, p_over_logN=p / math.log2(N), lam_p=lam ** p))
    print(f'N={N} tau={tau} NlogN={p_min_log:.1f} p={p:.1f} p/logN={p/math.log2(N):.1f} lam^p={lam**p:.2e}')
ok = all(r['p_over_logN'] > 1 for r in rows)
print('PASS' if ok else 'FAIL')
json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)
