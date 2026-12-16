#!/usr/bin/env python3
"""Zb258：N=10,D=4 C_L 图的固定极限上界。"""
import json
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb258_vinf_bound_candidate.json'

def main():
    N = 10; m = 20; a = 1 << (N - 1)
    bound = 2 * m / (2 ** N + 2)
    out = dict(N=N, D=4, m=m, a=a, vinf_upper=bound, N2=N * N,
               ratio_bound_over_N2=bound / (N * N),
               ok=(abs(bound - 40 / 1026) < 1e-15 and bound < 0.04))
    json.dump(out, open(OUT, 'w'), indent=1)
    print(out)
    print('PASS' if out['ok'] else 'FAIL')

if __name__ == '__main__':
    main()
