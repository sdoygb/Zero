#!/usr/bin/env python3
"""前层 gamma_1 的 q_d 精确分解：C(g)=<+|e^{i g C} O e^{-i g C}|+>, O=M1†P2†M2†C M2P2M1。
   输出：各 d 的 |q_d|^2、主导 d 的构型分解（按翻转格点/朝向）。"""
import numpy as np, sys
sys.path.insert(0,'/Users/oygb/Downloads/Zero/ZeroGPU/src')
import networkx as nx
from qaoa_sweetspot_scan import cost_vec

def build_ops(N,C,b1,g2,b2):
    I2=np.eye(2); X=np.array([[0,1],[1,0]],complex)
    def mix(b):
        M=np.array([[np.cos(b),-1j*np.sin(b)],[-1j*np.sin(b),np.cos(b)]])
        out=np.array([[1.0]],complex)
        for _ in range(N): out=np.kron(out,M)
        return out
    M1=mix(b1); M2=mix(b2)
    P2=np.diag(np.exp(-1j*g2*C))
    diagC=np.diag(C.astype(complex))
    O=M1.conj().T@P2.conj().T@M2.conj().T@diagC@M2@P2@M1
    return O

def qd_decompose(N,C,O):
    s=1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1)
    idx=np.arange(2**N); q={}
    detail={}
    for j in range(N):
        k=idx^(1<<j); dC=C[k]-C
        coh=2.0**(-N)
        for d in np.unique(dC[dC!=0]):
            m=np.where(dC==d)[0]
            # orientation: s_j = +1 / -1
            for sign in (1,-1):
                mm=m[s[m,j]==sign]
                if len(mm)==0: continue
                val=np.sum(O[k[mm],mm])*coh
                q[(int(d),j,sign)]=q.get((int(d),j,sign),0)+val
    return q

def run(tag,N,G,anchor):
    E=sorted(G.edges()); C=cost_vec(N,E)
    b1,g2,b2=anchor
    O=build_ops(N,C,b1,g2,b2)
    q=qd_decompose(N,C,O)
    # total per d
    tot={}
    for (d,j,sg),v in q.items():
        tot[d]=tot.get(d,0)+v
    var=sum(abs(v)**2 for v in tot.values())
    dom=max(tot,key=lambda d:abs(tot[d]))
    # coherence: phases of the per-site contributions at dominant d
    ph=[(j,sg,abs(v),np.angle(v)) for (d,j,sg),v in q.items() if d==dom]
    return {'tag':tag,'N':N,'var':float(var),'N2':float(var/(N*N)),'dom_d':int(dom),
            'dom_share':float(abs(tot[dom])**2/var) if var>0 else 0.0,
            'q_by_d':{str(k):float(abs(v)) for k,v in tot.items()},
            'dom_terms':[(j,sg,a,p) for j,sg,a,p in ph]}

if __name__=='__main__':
    anchors={'cycle6':(5.03,5.03,2.51),'cycle8':(5.03,5.03,2.51),'cycle10':(5.03,5.03,2.51)}
    out=[]
    for N in [6,8,10]:
        G=nx.cycle_graph(N)
        r=run('cycle',N,G,(5.03,5.03,2.51))
        out.append(r)
        print('N=%d var=%.2f var/N^2=%.3f dom d=%d |q_dom|=%.3f'%(r['N'],r['var'],r['N2'],r['dom_d'],abs(r['q_by_d'][str(r['dom_d'])])))
        print('  |q_d| by d:',{k:round(v,2) for k,v in sorted(r['q_by_d'].items(),key=lambda kv:-abs(float(kv[0])))})
        print('  dominant terms (site, sign, |q|, phase):',[(j,sg,round(a,3),round(p,2)) for j,sg,a,p in r['dom_terms']])
