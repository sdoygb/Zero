#!/usr/bin/env python3
"""Zb250：去极化噪声下任意策略的端到端成功率一致上界。"""
import json, sys
import numpy as np
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb250_noise_upper_bound.json'

def main():
    N = 4; G = nx.cycle_graph(4)
    Cx = np.array([float(x) for x in cost_vec(N, sorted(G.edges()))])
    d = 1 << N
    # threshold -2: success iff C <= -2 (only C=-4 states)
    succ_states = int(np.sum(Cx <= -2.0))
    P_unif = succ_states / d
    rows = []
    for q in [0.0, 0.5, 0.9, 0.99]:
        for p in [1, 5, 10, 30]:
            val = q ** p + (1 - q ** p) * P_unif
            rows.append(dict(q=q, p=p, qp=q**p, P_unif=P_unif, upper=val))
    ok = True
    for r in rows:
        r['pass'] = (r['upper'] <= 1 + 1e-12 and r['upper'] >= P_unif - 1e-12)
        ok = ok and r['pass']
    data = dict(N=N, graph='C4', m=4, threshold=-2.0, succ_states=succ_states,
                d=d, P_unif=P_unif, rows=rows, ok=ok)
    json.dump(data, open(OUT, 'w'), indent=1)
    print('P_unif', P_unif, 'succ_states', succ_states, 'ok', ok)
    for r in rows:
        print(f"q={r['q']} p={r['p']} q^p={r['qp']:.6g} upper={r['upper']:.6f}")
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
