#!/usr/bin/env python3
"""Zb270：N=5,6 单拷贝投影 gap 时间尺度与精确 τ_fix 对照。"""
import json, sys, math
import networkx as nx
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from zb246_true_gap_n4 import hplus_ops, single_gap
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb270_single_gap_n5_n6.json'

def prism():
    G = nx.Graph(); G.add_edges_from([(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)]); return G

def k33():
    G = nx.Graph()
    for i in range(3):
        for j in range(3): G.add_edge(i, 3 + j)
    return G

def main():
    graphs = [('C5',5,nx.cycle_graph(5)), ('K5',5,nx.complete_graph(5)),
              ('C6',6,nx.cycle_graph(6)), ('prism',6,prism()), ('K33',6,k33()),
              ('octahedral',6,nx.complete_multipartite_graph(2,2,2)), ('K6',6,nx.complete_graph(6))]
    tau = {}
    for src in ['zb267_tau_n5_n6.json', 'zb269_tau_n6_all.json']:
        d = json.load(open('/Users/oygb/Downloads/Zero/ZeroGPU/results/' + src))
        for r in d['rows']:
            tau[r['name']] = r['tau_fix']
    rows = []
    for name, N, G in graphs:
        Cp, Bp = hplus_ops(N, G)
        gs = 1 - single_gap(Cp, Bp)
        t = math.ceil(N * math.log(2) / gs)
        rows.append(dict(name=name, N=N, gap_single=gs, tau_single_gap=t,
                         tau_fix=tau.get(name), ratio=t / tau[name]))
    ok = all(r['tau_fix'] is not None and r['tau_single_gap'] > r['tau_fix'] for r in rows)
    json.dump({'rows': rows, 'ok': ok}, open(OUT, 'w'), indent=1)
    for r in rows: print(r, flush=True)
    print('PASS' if ok else 'FAIL')

if __name__ == '__main__':
    main()
