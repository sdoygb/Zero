"""Batched topology-dedup lightcone engine (numpy batch by k) with analytic per-layer gradients."""
import sys,time,numpy as np,networkx as nx
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_topology_20261222 import local_cone,canon_key
from lcqaoa import WeightedGraph,lightcone_gradient_adjoint

def build_groups(N,edges,p):
    g={}
    for e in edges:
        k,l,m=local_cone(N,edges,e,p); key=canon_key(k,l,m)
        if key not in g: g[key]=[k,l,m,0]
        g[key][3]+=1
    byk={}
    for k,l,m,cnt in g.values(): byk.setdefault(k,[]).append((l,m,cnt))
    return byk

def batch_group(topos,k,p,betas,gammas):
    B=len(topos); dim=1<<k
    x=np.arange(dim); bits=(x[None,:]>>np.arange(k)[:,None])&1; z=1-2*bits # k x dim
    E=np.zeros((B,dim)); obs=np.zeros((B,dim))
    for bi,(ledges,marked,cnt) in enumerate(topos):
        e=np.zeros(dim)
        for i,j in ledges: e+=z[i]*z[j]
        E[bi]=e
        i,j=marked; obs[bi]=0.5*(1-z[i]*z[j])
    psi=np.ones((B,dim),dtype=complex)/np.sqrt(dim)
    dps=[np.zeros((B,dim),dtype=complex) for _ in range(2*p)]
    def rot(arr,q,c,s):
        a=np.moveaxis(arr,q+1,0) # shape (2,B,...)
        a0=a[0].copy(); a1=a[1].copy()
        a[0]=c*a0-1j*s*a1; a[1]=-1j*s*a0+c*a1
        return np.moveaxis(a,0,q+1)
    for l in range(p):
        ph=np.exp(-1j*gammas[l]*E)
        psi=ph*psi
        for j in range(2*p): dps[j]=ph*dps[j]
        dps[p+l]=dps[p+l]+(-1j*E)*psi
        # B mixer layer l; reshape to (B,)+(2,)*k
        psi=psi.reshape((B,)+(2,)*k)
        for j in range(2*p): dps[j]=dps[j].reshape((B,)+(2,)*k)
        c=np.cos(betas[l]); s=np.sin(betas[l])
        for q in range(k):
            psi=rot(psi,q,c,s)
            for j in range(2*p): dps[j]=rot(dps[j],q,c,s)
            # derivative wrt beta_l: -i X on qubit q of rotated psi
            pa=np.moveaxis(psi,q+1,0); da=np.moveaxis(dps[l],q+1,0)
            da[0]=da[0]+(-1j)*pa[1]; da[1]=da[1]+(-1j)*pa[0]
            dps[l]=np.moveaxis(da,0,q+1)
        psi=psi.reshape((B,dim))
        for j in range(2*p): dps[j]=dps[j].reshape((B,dim))
    vals=np.sum(obs*np.abs(psi)**2,axis=1)
    grads=np.array([np.sum(obs*np.conj(psi)*d,axis=1) for d in dps])
    grads=2*np.real(grads) # shape 2p x B
    counts=np.array([t[2] for t in topos])
    return float(np.sum(vals*counts)), (grads*counts).sum(axis=1)

def engine_batched(N,edges,p,betas,gammas):
    byk=build_groups(N,edges,p)
    tv=0.0; tg=np.zeros(2*p)
    for k,topos in byk.items():
        v,g=batch_group(topos,k,p,betas,gammas); tv+=v; tg+=g
    return tv,tg,sum(len(v) for v in byk.values())
if __name__=='__main__':
    betas=[0.37,0.21,0.11]; gammas=[0.29,0.43,0.17]
    cases=[]
    for N in [8,12,16]:
        G=nx.random_regular_graph(3,N,seed=20261222); cases.append((f'rand3_{N}',N,sorted(tuple(sorted(e)) for e in G.edges())))
    cases.append(('K16',16,[(i,j) for i in range(16) for j in range(i+1,16)]))
    for name,N,edges in cases:
        g=WeightedGraph(n=N,edges=tuple((i,j,1.0) for i,j in edges),objective='maxcut')
        for p in [2,3]:
            t0=time.time(); v,tg,ng=engine_batched(N,edges,p,betas[:p],gammas[:p]); t1=time.time()
            gr=lightcone_gradient_adjoint(g,[-2*x for x in gammas[:p]],betas[:p],p=p,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64)
            t2=time.time()
            print(f'{name} p{p}: own v={v:.10f} t={t1-t0:.4f}s | LC v={gr.value:.10f} t={t2-t1:.4f}s | diff={abs(v-gr.value):.2e}')
