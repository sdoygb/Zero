"""Local-cone truncation for real IEEE p=2 QAOA: cap local cone to K nearest nodes."""
import sys,time,numpy as np
sys.path.append('.')
from zero_ieee_powergrid_20261223 import parse_case
from zero_engine_adjoint_grad_20261222 import eval_adjoint

def prepare_trunc(N,edges,p,K):
    adj=[set() for _ in range(N)]
    for i,j in edges: adj[i].add(j);adj[j].add(i)
    def canon(k,ledges,marked):
        a=[[] for _ in range(k)]
        for i,j in ledges:a[i].append(j);a[j].append(i)
        colors=[1 if i in marked else 0 for i in range(k)]
        for _ in range(k):
            new=[(colors[i],tuple(sorted(colors[j] for j in a[i]))) for i in range(k)]
            vals={v:idx for idx,v in enumerate(sorted(set(new)))}
            nc=[vals[v] for v in new]
            if nc==colors:break
            colors=nc
        return (k,len(ledges),tuple(sorted(colors)),tuple(sorted((min(colors[i],colors[j]),max(colors[i],colors[j])) for i,j in ledges)))
    groups={}
    for e in edges:
        dist={v:0 for v in e}; frontier=set(e)
        for step in range(1,p+1):
            nf=set()
            for v in frontier:
                for w in adj[v]:
                    if w not in dist: dist[w]=step;nf.add(w)
            frontier=nf
        if len(dist)>K:
            keep=set(e); rest=sorted([v for v in dist if v not in keep],key=lambda v:(dist[v],-len(adj[v]),v))
            keep.update(rest[:K-len(keep)]); nodes=sorted(keep)
        else: nodes=sorted(dist)
        mp={v:i for i,v in enumerate(nodes)}
        ledges=[(mp[i],mp[j]) for i,j in edges if i in mp and j in mp]
        marked=tuple(sorted(mp[v] for v in e));key=canon(len(nodes),ledges,marked)
        if key not in groups: groups[key]=[len(nodes),ledges,marked,0]
        groups[key][3]+=1
    byk={}
    for k,l,m,c in groups.values(): byk.setdefault(k,[]).append((l,m,c))
    prep={}
    for k,items in byk.items():
        B=len(items);dim=1<<k;x=np.arange(dim);bits=(x[None,:]>>np.arange(k)[:,None])&1;z=1-2*bits
        E=np.zeros((B,dim));obs=np.zeros((B,dim));counts=np.zeros(B)
        for bi,(l,m,cnt) in enumerate(items):
            e=np.zeros(dim)
            for i,j in l:e+=z[i]*z[j]
            E[bi]=e;i,j=m;obs[bi]=0.5*(1-z[i]*z[j]);counts[bi]=cnt
        prep[k]=(E,obs,counts,dim)
    return prep

if __name__=='__main__':
    N,edges,br=parse_case('ieee_case30.m')
    betas=[0.37,0.21];gammas=[0.29,0.43]
    # exact reference computed earlier via prepare() 17s; recompute here with K=99? skip use full prepare
    from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint as ev
    t=time.time();prep_full=prepare(N,edges,2);vfull,gfull=ev(prep_full,2,betas,gammas);tfull=time.time()-t
    print('exact',vfull,'time',tfull)
    for K in [8,10,12,14,16,18,20]:
        t=time.time();prep=prepare_trunc(N,edges,2,K);tprep=time.time()-t
        t=time.time();v,g=ev(prep,2,betas,gammas);te=time.time()-t
        print(f'K={K} groups={sum(v[0].shape[0] for v in prep.values())} prep={tprep:.3f}s eval={te:.3f}s v={v:.8f} err={abs(v-vfull):.4e} rel={abs(v-vfull)/vfull:.3e}',flush=True)
