#!/usr/bin/env python3
"""Zb286：C4 p=1 与 p=2 在噪声下的最小测量次数阈值对照（η'=0.9）。"""
import json, math
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb286_c4_depth_shot_tradeoff.json'
PG1 = 0.5398544579       # Zb271 全局最大基态概率
PG2 = 1.0                # Zb272 / Zb282 p=2 最大基态概率
PUNIF = 0.125
ETA = 0.9

def m_min(P, eta=ETA, cap=1000):
    if P >= eta: return 1
    if P <= 0: return None
    return math.ceil(math.log(1 - eta) / math.log(1 - P))

def main():
    rows = []
    for q in [1.0, 0.9, 0.7, 0.5, 0.0]:
        P1 = q * PG1 + (1 - q) * PUNIF
        P2 = q * q * PG2 + (1 - q * q) * PUNIF
        rows.append(dict(q=q, P1=P1, P2=P2, M1=m_min(P1), M2=m_min(P2),
                         S2_1=1 - (1 - P1) ** 2, S2_2=1 - (1 - P2) ** 2))
        print(rows[-1], flush=True)
    ok = all(r['M1'] is not None and r['M2'] is not None for r in rows)
    json.dump({'rows': rows, 'eta': ETA, 'ok': ok}, open(OUT, 'w'), indent=1)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
