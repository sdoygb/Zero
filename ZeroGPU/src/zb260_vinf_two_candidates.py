#!/usr/bin/env python3
"""Zb260：两张固定 D=4 C_L 图（N=10,11）的 V∞ 上界对照。"""
import json
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb260_vinf_two_candidates.json'

def main():
    rows = []
    for N, m in [(10, 20), (11, 22)]:
        bound = 2 * m / (2 ** N + 2)
        rows.append(dict(N=N, D=4, m=m, vinf_upper=bound, N2=N * N,
                         ratio=bound / (N * N)))
    ok = all(r['vinf_upper'] < 0.04 and r['ratio'] < 4e-4 for r in rows)
    out = dict(rows=rows, ok=ok)
    json.dump(out, open(OUT, 'w'), indent=1)
    print(out)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
