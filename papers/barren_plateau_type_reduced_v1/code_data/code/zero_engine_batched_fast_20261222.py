"""Faster stacked-batch topology engine (states stacked S=1+2p, vectorized rotations)."""
import sys,time,numpy as np,networkx as nx
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_batched_20261222 import build_groups
from lcqaoa import WeightedGraph,lightcone_gradient_adjoint

def batch_group_fast(topos,k,p,betas,gammas):
    B=len(topos); dim=1<<k; S=1+2*p
    x=np.arange(dim); bits=(x[None,:]>>np.arange(k)[:,None])&1; z=1-2*bits
    E=np.zeros((B,dim)); obs=np.zeros((B,dim))
    for bi,(ledges,marked,cnt) in enumerate(topos):
        e=np.zeros(dim)
        for i,j in ledges: e+=z[i]*z[j]
        E[bi]=e
        i,j=marked; obs[bi]=0.5*(1-z[i]*z[j])
    states=np.zeros((S,B,dim),dtype=complex); states[0]=1/np.sqrt(dim)
    for l in range(p):
        ph=np.exp(-1j*gammas[l]*E)
        states*=ph[None,:,:]
        states[1+p+l] += (-1j*E)*states[0]
        states=states.reshape((S,B)+(2,)*k)
        c=np.cos(betas[l]); s=np.sin(betas[l])
        for q in range(k):
            # move qubit axis q+2 to front -> (2,S,B,...)
            arr=np.moveaxis(states,q+2,0)
            a0=arr[0].copy(); a1=arr[1].copy()
            arr[0]=c*a0-1j*s*a1; arr[1]=-1j*s*a0+c*a1
            # beta derivative channel index 1+l (in S)
            arr[0,1+l]=arr[0,1+l]+(-1j)*arr[1,0]
            arr[1,1+l]=arr[1,1+l]+(-1j)*arr[0,0]
            states=np.moveaxis(arr,0,q+2)
        states=states.reshape((S,B,dim))
    psi=states[0]
    vals=np.sum(obs*np.abs(psi)**2,axis=1)
    grads=2*np.real(np.sum(obs[None,:,:]*np.conj(psi)[None,:,:]*states[1:],axis=2))
    counts=np.array([t[2] for t in topos])
    return float(np.sum(vals*counts)),(grads*counts).sum(axis=1)

def engine_batched_fast(N,edges,p,betas,gammas):
    byk=build_groups(N,edges,p); tv=0.0; tg=np.zeros(2*p)
    for k,topos in byk.items():
        v,g=batch_group_fast(topos,k,p,betas,gammas); tv+=v; tg+=g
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
            t0=time.time(); v,tg,ng=engine_batched_fast(N,edges,p,betas[:p],gammas[:p]); t1=time.time()
            gr=lightcone_gradient_adjoint(g,[-2*x for x in gammas[:p]],betas[:p],p=p,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64)
            t2=time.time()
            print(f'{name} p{p}: ownfast v={v:.10f} t={t1-t0:.4f}s | LC t={t2-t1:.4f}s | diff={abs(v-gr.value):.2e}')
