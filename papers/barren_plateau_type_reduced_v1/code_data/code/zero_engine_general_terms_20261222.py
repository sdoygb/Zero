"""General local Z-term diagonal cost engine (arbitrary support size, nonuniform coeffs) + adjoint."""
import sys,time,itertools,numpy as np,networkx as nx
sys.path.append('.')
from zero_engine_adjoint_grad_20261222 import eval_adjoint
from scipy.linalg import expm

def canon_hyper(k,terms,locS):
    # terms list (support tuple,coeff); color refinement via hyperedges
    marked=set(locS)
    colors=[1 if i in marked else 0 for i in range(k)]
    for _ in range(k):
        sig=[]
        for i in range(k):
            nb=[]
            for s,c in terms:
                if i in s:
                    others=tuple(sorted(colors[v] for v in s if v!=i))
                    nb.append((round(c,8),others))
            sig.append((colors[i],tuple(sorted(nb,key=repr))))
        vals={v:idx for idx,v in enumerate(sorted(set(sig),key=repr))}
        nc=[vals[v] for v in sig]
        if nc==colors: break
        colors=nc
    hsig=tuple(sorted((tuple(sorted(colors[v] for v in s)),round(c,8)) for s,c in terms))
    return (k,tuple(sorted(colors)),hsig,tuple(sorted(colors[v] for v in locS)))

def prepare_terms(N,terms,p):
    # terms: dict support tuple -> coeff
    terms={tuple(sorted(s)):c for s,c in terms.items() if abs(c)>1e-15}
    # hypergraph adjacency for expansion
    def expand(V):
        W=set(V)
        for s in terms:
            if any(v in V for v in s): W.update(s)
        return W
    groups={}
    for S,coef in terms.items():
        V=set(S)
        for _ in range(p): V=expand(V)
        V=sorted(V);mp={v:k for k,v in enumerate(V)}
        lterms=sorted((tuple(sorted(mp[v] for v in s)),c) for s,c in terms.items() if all(v in mp for v in s))
        locS=tuple(sorted(mp[v] for v in S)); key=canon_hyper(len(V),lterms,locS)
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
            E[bi]=e;pr=np.ones(dim)
            for v in locS: pr*=z[v]
            obs[bi]=pr;counts[bi]=wgt
        prep[k]=(E,obs,counts,dim)
    return prep
def value_grad(N,terms,p,betas,gammas):
    prep=prepare_terms(N,terms,p);return eval_adjoint(prep,p,betas,gammas)

def exact_dense(N,terms,p,betas,gammas):
    dim=1<<N;x=np.arange(dim);E=np.zeros(dim)
    for s,c in terms.items():
        pr=np.ones(dim)
        for v in s: pr*=1-2*((x>>v)&1)
        E+=c*pr
    C=sum(((1-2*((x>>v)&1))*1 for v in range(N)),np.zeros(dim)) # not used
    # terms as dict; compute full C operator
    C=np.zeros(dim,dtype=complex)
    for s,c in terms.items():
        pr=np.ones(dim)
        for v in s: pr*=1-2*((x>>v)&1)
        C+=c*pr
    psi=np.exp(-1j*gammas[0]*E)/np.sqrt(dim)
    for l in range(p):
        # mixer
        psi=psi.reshape([2]*N)
        cc=np.cos(betas[l]);ss=np.sin(betas[l])
        for q in range(N):
            arr=np.moveaxis(psi,q,0);a0=arr[0].copy();a1=arr[1].copy();arr[0]=cc*a0-1j*ss*a1;arr[1]=-1j*ss*a0+cc*a1;psi=np.moveaxis(arr,0,q)
        psi=psi.reshape(dim)
        if l<p-1: psi=np.exp(-1j*gammas[l+1]*E)*psi
    return float(np.real(np.vdot(psi,C*psi)))

if __name__=='__main__':
    rng=np.random.default_rng(20261223)
    # random 3-body terms N6
    N=6;terms={}
    for s in [(0,1,2),(1,2,3),(2,3,4),(3,4,5),(0,4,5)]: terms[s]=rng.uniform(-1,1)
    # add nonuniform 1/2 body
    terms[(0,)]=0.37; terms[(1,4)]=-0.23; terms[(2,5)]=0.81
    betas=[0.37,0.21];gammas=[0.29,0.43]
    v,g=value_grad(N,terms,2,betas,gammas);ex=exact_dense(N,terms,2,betas,gammas)
    print('N6 3body own',v,'exact',ex,'diff',abs(v-ex))
