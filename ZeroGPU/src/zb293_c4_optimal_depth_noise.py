#!/usr/bin/env python3
"""Zb293：C4 上固定 q 下 p=1..6 的单次成功概率与最优深度。"""
import json, math
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb293_c4_optimal_depth_noise.json'
PG1 = 0.5398544579
PUNIF = 0.125

def P(p, q):
    if p == 1:
        return q * PG1 + (1 - q) * PUNIF
    return q ** p + (1 - q ** p) * PUNIF

def main():
    q_star = 8 * (PG1 - PUNIF) / 7
    rows = []
    for q in [1.0, 0.9, 0.7, 0.5, 0.474119, 0.3, 0.1, 0.0]:
        vals = {p: P(p, q) for p in range(1, 7)}
        best = max(vals, key=vals.get)
        rows.append(dict(q=q, q_star=q_star, vals=vals, best_p=best,
                         best_val=vals[best]))
        print(rows[-1], flush=True)
    ok = (0 < q_star < 1 and all(P(p, 0.9) < P(2, 0.9) for p in range(3, 7))
          and P(1, 0.3) > P(2, 0.3) and P(1, 0.9) < P(2, 0.9))
    json.dump({'q_star': q_star, 'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
