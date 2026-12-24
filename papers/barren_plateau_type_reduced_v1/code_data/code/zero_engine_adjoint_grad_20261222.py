"""Batched topology engine with adjoint gradient (instead of forward-mode 2p derivatives)."""
import sys,time,numpy as np,networkx as nx
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_batched_20261222 import build_groups
from lcqaoa import WeightedGraph, lightcone_gradient_adjoint

def prepare(N,edges,p):
    byk=build_groups(N,edges,p); out={}
    for k,topos in byk.items():
        B=len(topos);dim=1<<k;x=np.arange(dim)
        bits=(x[None,:]>>np.arange(k)[:,None])&1; z=1-2*bits
        E=np.zeros((B,dim));obs=np.zeros((B,dim))
        for bi,(ledges,marked,cnt) in enumerate(topos):
            e=np.zeros(dim)
            for i,j in ledges:e+=z[i]*z[j]
            E[bi]=e;i,j=marked;obs[bi]=0.5*(1-z[i]*z[j])
        counts=np.array([t[2] for t in topos])
        out[k]=(E,obs,counts,dim)
    return out

def mixer(states,beta,k):
    # states shape (...,dim) flat; apply e^{-i beta sum_q X_q}
    dim=states.shape[-1]; c=np.cos(beta);s=np.sin(beta)
    out=states
    for q in range(k):
        step=1<<q;block=step<<1;high=dim//block
        a=out.reshape(out.shape[:-1]+(high,2,step))
        a0=a[...,:,0,:].copy();a1=a[...,:,1,:].copy()
        a[...,:,0,:]=c*a0-1j*s*a1
        a[...,:,1,:]=-1j*s*a0+c*a1
        out=a.reshape(out.shape)
    return out

def xsum(states,k):
    # sum_q X_q states; shape (B,dim)
    B,dim=states.shape; out=np.zeros_like(states)
    for q in range(k):
        step=1<<q;block=step<<1;high=dim//block
        a=states.reshape(B,high,2,step); o=out.reshape(B,high,2,step)
        o[:,:,0,:]+=a[:,:,1,:]
        o[:,:,1,:]+=a[:,:,0,:]
    return out

def eval_adjoint(prep,p,betas,gammas):
    tv=0.0; gb=np.zeros(p); gg=np.zeros(p)
    for k,(E,obs,counts,dim) in prep.items():
        B=E.shape[0]; sqrtdim=np.sqrt(dim)
        psi=np.ones((B,dim),dtype=complex)/sqrtdim
        after_c=[]; after_l=[]
        for l in range(p):
            psi=psi*np.exp(-1j*gammas[l]*E); after_c.append(psi.copy())
            psi=mixer(psi,betas[l],k); after_l.append(psi.copy())
        vals=np.sum(obs*np.abs(psi)**2,axis=1)
        tv+=float(np.sum(vals*counts))
        adj=obs*psi
        for l in range(p-1,-1,-1):
            # beta gradient: dpsi = -i X_sum after_l[l]
            db=-1j*xsum(after_l[l],k)
            gb_l=2*np.real(np.sum(np.conj(adj)*db,axis=1))
            gb[l]+=float(np.dot(gb_l,counts))
            adj=mixer(adj,-betas[l],k)
            # gamma gradient: dpsi = -i E after_c[l]
            dg=-1j*E*after_c[l]
            gg_l=2*np.real(np.sum(np.conj(adj)*dg,axis=1))
            gg[l]+=float(np.dot(gg_l,counts))
            adj=adj*np.exp(1j*gammas[l]*E)
    return tv,np.concatenate([gb,gg])

if __name__=='__main__':
    betas=[0.37,0.21,0.11]; gammas=[0.29,0.43,0.17]
    cases=[]
    for N in [8,12,16]:
        G=nx.random_regular_graph(3,N,seed=20261222);cases.append((f'rand3_{N}',N,sorted(tuple(sorted(e)) for e in G.edges())))
    cases.append(('K16',16,[(i,j) for i in range(16) for j in range(i+1,16)]))
    for name,N,edges in cases:
        g=WeightedGraph(n=N,edges=tuple((i,j,1.0) for i,j in edges),objective='maxcut')
        for p in [2,3]:
            prep=prepare(N,edges,p);t0=time.time();v,tg=eval_adjoint(prep,p,betas[:p],gammas[:p]);t1=time.time()
            gr=lightcone_gradient_adjoint(g,[-2*x for x in gammas[:p]],betas[:p],p=p,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64);t2=time.time()
            # LC order gamma,beta; map to our beta,gamma_Z
            lc=np.concatenate([gr.gradient[p:],-2*gr.gradient[:p]])
            print(f'{name} p{p}: own_adj v={v:.10f} t={t1-t0:.4f}s | LC t={t2-t1:.4f}s | dV={abs(v-gr.value):.2e} dG={np.max(np.abs(tg-lc)):.2e}')
