#!/usr/bin/env python3
"""Zb275：C4 上 p=1 在去极化噪声与有限采样下的成功率上界。"""
import json
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb275_c4_p1_noise_shot_upper.json'
SRC = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb271_c4_p1_expressivity.json'

def main():
    d = json.load(open(SRC))
    p0 = d['max_ground_prob']; punif = 2 / 16  # C4 has 2 ground states out of 16
    rows = []
    for q in [1.0, 0.9, 0.7, 0.5, 0.0]:
        pn = q * p0 + (1 - q) * punif
        shots = {str(M): 1 - (1 - pn) ** M for M in [1, 2, 5, 10]}
        rows.append(dict(q=q, p_noisy_upper=pn, shots=shots))
        print(dict(q=q, p_noisy_upper=pn, shots=shots), flush=True)
    ok = all(r['p_noisy_upper'] < 0.9 for r in rows)
    json.dump({'max_ground_prob': p0, 'punif': punif, 'rows': rows, 'ok': ok},
              open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
