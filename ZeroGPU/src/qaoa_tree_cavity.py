import numpy as np
from scipy.optimize import minimize

def build(d,p):
    adj={0:[1],1:[0]}; nxt=2; frontier=[0,1]; depth={0:0,1:0}
    for lev in range(1,p+1):
        new=[]
        for u in frontier:
            for _ in range(d-1):
                w=nxt; nxt+=1; adj[u].append(w); adj[w]=[u]; depth[w]=lev; new.append(w)
        frontier=new
    return adj,depth

def trajs(p):
    return np.array([[ (i>>t)&1 for t in range(p+1)] for i in range(1<<(p+1))])

def solve(d,p,betas,gammas):
    adj,depth=build(d,p); traj=trajs(p); T=len(traj); sp=1-2*traj
    fin=traj[:,p]
    par={v:adj[v][0] for v in adj if v not in (0,1)}
    children={v:[u for u in adj[v] if u!=par.get(v,None)] for v in adj}
    children[0]=[c for c in adj[0] if c!=1]; children[1]=[c for c in adj[1] if c!=0]
    # complex amplitude per trajectory
    L=np.ones(T,dtype=complex)
    for t in range(1,p+1):
        c,s=np.cos(betas[t-1]),np.sin(betas[t-1])
        R=np.array([[c,-1j*s],[-1j*s,c]])
        L*=R[traj[:,t],traj[:,t-1]]
    lw=(L[:,None]*L.conj()[None,:])*0.5
    eqfin=(fin[:,None]==fin[None,:])
    P=np.ones((T,T),dtype=complex)
    for t in range(1,p+1):
        P*=np.exp(1j*gammas[t-1]*np.outer(sp[:,t-1],sp[:,t-1]))
    order=sorted([v for v in adj if v not in (0,1)],key=lambda v:-depth[v])
    Msg={}
    for v in order:
        W=lw.copy()
        for c in children[v]: W=W*Msg[c]
        W=W*eqfin
        M=P@W@P.conj().T
        M=M*eqfin
        Msg[v]=M
    W0=lw.copy()
    for c in children[0]: W0=W0*Msg[c]
    W0=W0*eqfin
    W1=lw.copy()
    for c in children[1]: W1=W1*Msg[c]
    W1=W1*eqfin
    s0=(1-2*fin).astype(complex); s1=(1-2*fin).astype(complex)
    E=np.sum((W0*s0[:,None]).T @ P @ (W1*s1[:,None]) * np.conj(P))
    return np.real(E)

import sys
sys.path.insert(0,'ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, SQ, state
edges=[(0,1),(0,2),(0,3),(1,4),(1,5)]; n=6
C=cost_vec(n,edges); psi0=np.ones(2**n,complex)/SQ(2**n)
sZ=np.array([1-2*((np.arange(2**n)>>v)&1) for v in range(n)])
def sv(b,g):
    psi=state(psi0,np.array([b]),np.array([g]),n,C)
    return np.real(np.sum(np.conj(psi)*psi*sZ[0]*sZ[1]))
for (b,g) in [(0.3,0.3),(1.0,0.5),(np.pi/4,np.pi/4)]:
    print(f"p=1 b={b:.2f} g={g:.2f}: sv={sv(b,g):.4f} cavity={solve(3,1,[b],[g]):.4f}")
rng=np.random.default_rng(3)
for p in [1,2,3]:
    def neg(x): return solve(3,p,x[:p],x[p:])
    best=1e9
    for _ in range(6):
        r=minimize(neg,rng.uniform(0,2*np.pi,2*p),method='BFGS',options=dict(maxiter=100))
        best=min(best,r.fun)
    print(f"p={p}: <Z0Z1>={best:.4f}  cut fraction={(1-best)/2:.4f}", flush=True)
