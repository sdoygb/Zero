"""Self-developed topology-deduplicated lightcone engine + benchmark vs LC on complete graphs."""
import numpy as np, networkx as nx, time, sys
sys.path.append('vendor_lcqaoa')
from lcqaoa import WeightedGraph, lightcone_expectation

def local_cone(N,edges,seed_nodes,p):
    adj=[set() for _ in range(N)]
    for i,j in edges: adj[i].add(j); adj[j].add(i)
    V=set(seed_nodes)
    for _ in range(p):
        W=set(V)
        for v in V: W|=adj[v]
        V=W
    V=sorted(V); mp={v:k for k,v in enumerate(V)}
    ledges=[(mp[i],mp[j]) for i,j in edges if i in mp and j in mp]
    marked=tuple(sorted(mp[v] for v in seed_nodes))
    return len(V),ledges,marked

def canon_key(k,ledges,marked):
    # color refinement with marked nodes color 1, others 0; include degrees and edge count
    adj=[[] for _ in range(k)]
    for i,j in ledges: adj[i].append(j); adj[j].append(i)
    colors=[1 if i in marked else 0 for i in range(k)]
    for _ in range(k):
        new=[(colors[i],tuple(sorted(colors[j] for j in adj[i]))) for i in range(k)]
        vals={v:idx for idx,v in enumerate(sorted(set(new)))}
        newc=[vals[v] for v in new]
        if newc==colors: break
        colors=newc
    return (k,len(ledges),tuple(sorted(colors)),tuple(sorted((min(colors[i],colors[j]),max(colors[i],colors[j])) for i,j in ledges)))

def local_cut_value(k,ledges,marked,p,beta,gamma):
    dim=1<<k; x=np.arange(dim); E=np.zeros(dim)
    for i,j in ledges: E += (1-2*((x>>i)&1))*(1-2*((x>>j)&1))
    psi=np.exp(-1j*gamma*E)/np.sqrt(dim); psi=psi.reshape([2]*k)
    c=np.cos(beta); s=np.sin(beta)
    for layer in range(p):
        # already applied C for layer0; apply B then C for next
        for q in range(k):
            arr=np.moveaxis(psi,q,0); a0=arr[0].copy(); a1=arr[1].copy()
            arr[0]=c*a0-1j*s*a1; arr[1]=-1j*s*a0+c*a1; psi=np.moveaxis(arr,0,q)
        if layer<p-1:
            psi=psi.reshape(dim); psi=np.exp(-1j*gamma*E)*psi; psi=psi.reshape([2]*k)
    psi=psi.reshape(dim)
    i,j=marked; obs=(1-((1-2*((x>>i)&1))*(1-2*((x>>j)&1))))/2
    return float(np.real(np.vdot(psi,obs*psi)))

def engine_cut(N,edges,p,beta,gamma):
    # group edges by canonical topology
    groups={}
    for e in edges:
        k,ledges,marked=local_cone(N,edges,e,p)
        key=canon_key(k,ledges,marked)
        if key not in groups: groups[key]=(k,ledges,marked,0,0.0)
        k,l,m,cnt,val=groups[key]; groups[key]=(k,l,m,cnt+1,val)
    total=0.0
    for key,(k,l,m,cnt,val) in groups.items():
        if val==0.0: val=local_cut_value(k,l,m,p,beta,gamma)
        total += cnt*val
    return total,len(groups),len(edges)
if __name__=='__main__':
    for N in [8,10,12,14,16]:
        edges=[(i,j) for i in range(N) for j in range(i+1,N)]
        for p in [2,3]:
            t0=time.time(); v,ng,m=engine_cut(N,edges,p,0.37,0.29); t1=time.time()
            g=WeightedGraph(n=N,edges=tuple((i,j,1.0) for i,j in edges),objective='maxcut')
            r=lightcone_expectation(g,[-2*0.29]*p,[0.37]*p,p=p,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64)
            t2=time.time()
            print(f'K{N} p{p}: own={v:.10f} groups={ng}/{m} t={t1-t0:.4f}s | LC={r.value:.10f} status={r.status} t={t2-t1:.4f}s | diff={abs(v-r.value) if r.status=="ok" else None}')
