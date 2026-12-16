#!/usr/bin/env python3
"""Zb251：有限采样 + 去极化噪声 + 小邻域随机初值的联合成功率上界。"""
import json, sys
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb251_joint_upper_bound.json'

def main():
    N = 4; G = nx.cycle_graph(4)
    Cx = np.array([float(x) for x in cost_vec(N, sorted(G.edges()))])
    d = 1 << N
    P_unif = float(np.sum(Cx <= -2.0) / d)
    rows = []
    for q, p in [(0.9, 10), (0.9, 30), (0.5, 10)]:
        b0 = q ** p + (1 - q ** p) * P_unif
        b_small = (1 - q ** p) * P_unif
        for M in [1, 2, 5, 10]:
            rows.append(dict(q=q, p=p, M=M,
                             noise_only=b0,
                             joint_finite=min(1.0, M * b0),
                             small_init_finite=min(1.0, M * b_small)))
    ok = all(0 <= r['joint_finite'] <= 1 and 0 <= r['small_init_finite'] <= 1 for r in rows)
    data = dict(N=N, graph='C4', threshold=-2.0, P_unif=P_unif, rows=rows, ok=ok)
    json.dump(data, open(OUT, 'w'), indent=1)
    print('P_unif', P_unif, 'ok', ok)
    for r in rows:
        print(f"q={r['q']} p={r['p']} M={r['M']} noise={r['noise_only']:.6f} "
              f"joint={r['joint_finite']:.6f} small={r['small_init_finite']:.6f}")
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
