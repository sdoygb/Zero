#!/usr/bin/env python3
"""前层 gamma_1 的非退化锚点扫描：q_d 频率分解、主导频率、N 标度。"""
import numpy as np, sys, json
sys.path.insert(0,'/Users/oygb/Downloads/Zero/ZeroGPU/src')
import networkx as nx
from qaoa_sweetspot_scan import cost_vec, SQ, phase, mixer

def var_g1(N,C,b1,b2,g2,grid=24):
    psi0=np.ones(2**N,complex)/SQ(2**N)
    gs=np.linspace(0,2*np.pi,grid,endpoint=False); vals=[]
    for g1 in gs:
        psi=psi0
        for b,g in zip([b1,b2],[g1,g2]): psi=phase(psi,g,C); psi=mixer(psi,b,N)
        vals.append(np.real(np.vdot(psi,C*psi)))
    vals=np.array(vals); c=np.fft.fft(vals)/grid
    d=np.round(np.fft.fftfreq(grid,d=1/grid)).astype(int)
    q={int(dd):abs(cc)**2 for dd,cc in zip(d,c) if dd!=0}
    return float(sum(q.values())), q

def scan(tag,N,G,grid=5):
    E=sorted(G.edges()); C=cost_vec(N,E)
    pts=np.linspace(0,2*np.pi,grid,endpoint=False)
    best=(0,None,None)
    for b1 in pts:
        for b2 in pts:
            for g2 in pts:
                v,q=var_g1(N,C,b1,b2,g2)
                if v>best[0]: best=(v,(b1,b2,g2),q)
    v,pt,q=best
    dom=max(q,key=q.get)
    return dict(tag=tag,N=N,max_var=v,pt=[float(x) for x in pt],dom_d=int(dom),
                dom_share=float(q[dom]/v), top5=sorted(q.items(),key=lambda kv:-kv[1])[:5], N2=v/(N*N))

if __name__=='__main__':
    out=[]
    for N in [6,8,10]:
        out.append(scan('cycle',N,nx.cycle_graph(N)))
    out.append(scan('reg3',8,nx.random_regular_graph(3,8,seed=3)))
    json.dump(out,open('/Users/oygb/Downloads/Zero/ZeroGPU/results/front_gamma1_scan.json','w'),indent=1,default=float)
    for r in out:
        print(r['tag'],r['N'],'maxVar=%.2f'%r['max_var'],'var/N^2=%.3f'%r['N2'],'dom d=%d share=%.2f'%(r['dom_d'],r['dom_share']),'pt=',[round(x,2) for x in r['pt']])
