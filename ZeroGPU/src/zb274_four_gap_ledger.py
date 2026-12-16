#!/usr/bin/env python3
"""Zb274：QAOA 连通正则四缺口的已证判定与开放项汇总核对。"""
import json
BASE = '/Users/oygb/Downloads/Zero/ZeroGPU/results/'
OUT = BASE + 'zb274_four_gap_ledger.json'

def load(name):
    return json.load(open(BASE + name))

def main():
    b257 = load('zb257_candidate_verified.json')
    b259 = load('zb259_candidate_n11_verified.json')
    b261 = load('zb261_vinf_exact_two.json')
    b264 = load('zb264_deep_variance_candidates.json')
    b265 = load('zb265_noisy_finite_shot_n2.json')
    b269 = load('zb269_tau_n6_all.json')
    b271 = load('zb271_c4_p1_expressivity.json')
    b272 = load('zb272_c4_p2_full_torus.json')
    b273 = load('zb273_tau_regular_small.json')
    rows = []
    rows.append(dict(gap=1, item='C_L 计算机辅助证书', value=[b257['ok'], b259['ok']]))
    rows.append(dict(gap=2, item='N=2..6 正则图 tau_fix 张数', value=len(b273['rows'])))
    rows.append(dict(gap=2, item='N=6 tau_fix', value={r['name']: r['tau_fix'] for r in b269['rows']}))
    rows.append(dict(gap=3, item='N=2 p=1 q=0.9 最大噪声成功率', value=[r for r in b265['rows'] if r['q'] == 0.9][0]['noisy_max']))
    rows.append(dict(gap=3, item='C4 p=1 最大基态概率', value=b271['max_ground_prob']))
    rows.append(dict(gap=3, item='C4 p=2 成功数', value=b272['success']))
    rows.append(dict(gap=4, item='两图 V∞', value=[r['vinf'] for r in b261['rows']]))
    rows.append(dict(gap=4, item='两图 p=30 Vp', value=[r['mean'] for r in b264['rows'] if r['p'] == 30]))
    ok = (b257['ok'] and b259['ok'] and len(b273['rows']) == 11 and b271['ok'] and b272['ok'])
    out = dict(rows=rows, ok=ok)
    json.dump(out, open(OUT, 'w'), indent=1)
    for r in rows: print(r)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
