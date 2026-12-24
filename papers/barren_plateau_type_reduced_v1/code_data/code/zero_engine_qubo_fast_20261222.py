"""Canonical topology-dedup QUBO+fields engine with adjoint gradient."""
import sys,time,numpy as np
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_adjoint_grad_20261222 import eval_adjoint
from zero_engine_qubo_20261222 import qubo_spin_terms
from lcqaoa import WeightedGraph, lightcone_gradient_adjoint

def canon_qubo_key(k,lterms,locS,fields_local):
    # local terms: list (support tuple, coeff); fields_local: dict node->field coeff (linear)
    # color refinement using marked support, fields, quadratic coeffs
    adj=[[] for _ in range(k)]
    qmat={}
    lin={i:0.0 for i in range(k)}
    for s,c in lterms:
        if len(s)==1: lin[s[0]]+=c
        elif len(s)==2:
            i,j=s; i,j=(i,j) if i<j else (j,i); qmat[(i,j)]=qmat.get((i,j),0.0)+c
            adj[i].append(j); adj[j].append(i)
    marked=set(locS)
    colors=[(1 if i in marked else 0, round(lin.get(i,0.0),8)) for i in range(k)]
    for _ in range(k):
        new=[]
        for i in range(k):
            nb=[]
            for j in adj[i]:
                w=round(qmat.get((min(i,j),max(i,j)),0.0),8)
                nb.append((colors[j],w))
            new.append((colors[i],tuple(sorted(nb))))
        vals={v:idx for idx,v in enumerate(sorted(set(new),key=repr))}
        nc=[vals[v] for v in new]
        if nc==colors: break
        colors=nc
    qsig=tuple(sorted((min(colors[i],colors[j]),max(colors[i],colors[j]),round(c,8)) for (i,j),c in qmat.items()))
    lsig=tuple(sorted((colors[i],round(c,8)) for i,c in lin.items() if abs(c)>1e-15))
    return (k,tuple(sorted(colors)),round(0.0,8),lsig,qsig,tuple(sorted(colors[i] for i in locS)))

def prepare_q(N,edges,fields,p):
    adj=[set() for _ in range(N)]
    for i,j,w in edges: adj[i].add(j);adj[j].add(i)
    const,terms=qubo_spin_terms(edges,fields)
    groups={}
    for S,coef in terms.items():
        V=set(S)
        for _ in range(p):
            W=set(V)
            for v in V: W|=adj[v]
            V=W
        V=sorted(V); mp={v:k for k,v in enumerate(V)}
        lterms=sorted((tuple(sorted(mp[v] for v in s)),c) for s,c in terms.items() if all(v in mp for v in s))
        locS=tuple(sorted(mp[v] for v in S))
        key=canon_qubo_key(len(V),lterms,locS,{})
        if key not in groups: groups[key]=[len(V),lterms,locS,0.0]
        groups[key][3]+=coef
    byk={}
    for k,lterms,locS,wgt in groups.values(): byk.setdefault(k,[]).append((lterms,locS,wgt))
    prep={}
    for k,items in byk.items():
        B=len(items);dim=1<<k;x=np.arange(dim);bits=(x[None,:]>>np.arange(k)[:,None])&1;z=1-2*bits
        E=np.zeros((B,dim));obs=np.zeros((B,dim));counts=np.zeros(B)
        for bi,(lterms,locS,wgt) in enumerate(items):
            e=np.zeros(dim)
            for s,c in lterms:
                pr=np.ones(dim)
                for v in s: pr*=z[v]
                e+=c*pr
            E[bi]=e; pr=np.ones(dim)
            for v in locS: pr*=z[v]
            obs[bi]=pr; counts[bi]=wgt
        prep[k]=(E,obs,counts,dim)
    return const,prep

def qval_grad(N,edges,fields,p,betas,gammas):
    const,prep=prepare_q(N,edges,fields,p); v,g=eval_adjoint(prep,p,betas,gammas); return const+v,g,len(prep)
if __name__=='__main__':
    cases=[]
    for N in [8,10,12]:
        edges=[(i,j,1.0) for i in range(N) for j in range(i+1,N)]; fields=[(i,0.5) for i in range(N)]; cases.append((f'K{N}qubo',N,edges,fields))
    for N in [8,12]:
        import networkx as nx
        G=nx.random_regular_graph(3,N,seed=20261222); edges=sorted((min(e),max(e),1.0) for e in G.edges()); fields=[(i,0.5) for i in range(N)]; cases.append((f'rand3_{N}qubo',N,edges,fields))
    for name,N,edges,fields in cases:
        betas=[0.37,0.21];gammas=[0.29,0.43]
        t0=time.time();v,g,ng=qval_grad(N,edges,fields,2,betas,gammas);t1=time.time()
        lc=WeightedGraph(n=N,edges=tuple(edges),fields=tuple((i,0.5) for i in range(N)),objective='qubo')
        gr=lightcone_gradient_adjoint(lc,gammas,betas,p=2,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64);t2=time.time()
        lc_g=np.concatenate([gr.gradient[2:],gr.gradient[:2]])
        print(f'{name} groups={ng} own={v:.10f} t={t1-t0:.4f}s | LC={gr.value:.10f} t={t2-t1:.4f}s | dV={abs(v-gr.value):.2e} dG={np.max(np.abs(g-lc_g)):.2e}')
