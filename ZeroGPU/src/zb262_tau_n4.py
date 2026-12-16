#!/usr/bin/env python3
"""Zb262：N=4 真双拷贝通道的混合时间 τ_N 与单拷贝投影对比。"""
import json, math
SRC = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb246_true_gap_n4.json'
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb262_tau_n4.json'

def main():
    src = json.load(open(SRC))
    N = 4
    tol = 1 / (2 ** N)  # 2^{-N}
    rows = []
    for r in src['rows']:
        gt = r['gap_true']; gs = r['gap_single']
        tau_t = math.ceil(N * math.log(2) / gt)
        tau_s = math.ceil(N * math.log(2) / gs)
        rows.append(dict(name=r['name'], gap_true=gt, gap_single=gs,
                         tau_true=tau_t, tau_single=tau_s,
                         ratio=tau_t / tau_s, ratio_gap=gt / gs))
    ok = all(x['tau_true'] > x['tau_single'] for x in rows)
    out = dict(N=N, tolerance=tol, rows=rows, max_ratio=max(x['ratio'] for x in rows), ok=ok)
    json.dump(out, open(OUT, 'w'), indent=1)
    for x in rows: print(x)
    print('max_ratio', out['max_ratio'], 'PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
