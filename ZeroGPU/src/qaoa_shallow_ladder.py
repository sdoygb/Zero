import numpy as np, itertools, json, sys

def ladder_edges(n):
    e=[]
    for i in range(n-1):
        e.append((2*i+0, 2*(i+1)+0))
        e.append((2*i+1, 2*(i+1)+1))
    for i in range(n):
        e.append((2*i+0, 2*i+1))
    return e

def cycle_edges(N):
    return [(i,(i+1)%N) for i in range(N)]

def cost_vals(N, edges):
    idx=np.arange(2**N, dtype=np.int64)
    bits=((idx[:,None]>>np.arange(N))&1).astype(np.float64)
    z=1-2*bits
    C=np.zeros(2**N)
    for (u,v) in edges:
        C+=z[:,u]*z[:,v]
    return C

def mixer_apply(psi, beta, N):
    c=np.cos(beta); s=-1j*np.sin(beta)
    for q in range(N):
        sh=[2]*N
        psi=psi.reshape(sh)
        psi=np.moveaxis(psi,0,q) if False else psi
        # apply on axis q via slicing
        sl=[slice(None)]*N
        sl[q]=0
        a=psi[tuple(sl)].copy()
        sl[q]=1
        b=psi[tuple(sl)].copy()
        psi[tuple(sl)] = c*a + s*b
        sl[q]=0
        psi[tuple(sl)] = c*b + s*a
        psi=psi.reshape(-1)
    return psi

def mixer_deriv(psi, N):
    out=np.zeros_like(psi)
    sh=[2]*N
    for q in range(N):
        p=psi.reshape(sh)
        ps=np.swapaxes(p, q, q)  # no-op
        # X_q: swap indices 0/1 on axis q
        ps=p.copy()
        ps=np.moveaxis(p, q, 0)
        a=ps[0].copy(); b=ps[1].copy()
        ps[0]=b; ps[1]=a
        ps=np.moveaxis(ps,0,q)
        out+=ps.reshape(-1)
    return out

def phase(psi, gamma, C):
    return psi*np.exp(-1j*gamma*C)

def qaoa_cost(betas, gammas, N, C):
    psi=np.ones(2**N, dtype=complex)/np.sqrt(2**N)
    for l in range(len(betas)):
        psi=phase(psi,gammas[l],C)
        psi=mixer_apply(psi,betas[l],N)
    return float(np.sum(np.abs(psi)**2*C)), psi

def grad(betas, gammas, N, C):
    p=len(betas)
    states=[np.ones(2**N, dtype=complex)/np.sqrt(2**N)]
    psi=states[0]
    for l in range(p):
        psi=phase(psi,gammas[l],C)
        psi=mixer_apply(psi,betas[l],N)
        states.append(psi)
    E=float(np.sum(np.abs(psi)**2*C))
    grads=[]
    for l in range(p):
        # d gamma_l
        d=-1j*C*phase(states[l], gammas[l], C)
        for lp in range(l,p):
            d=mixer_apply(d, betas[lp], N)
            if lp+1<p:
                d=phase(d, gammas[lp+1], C)
        grads.append(2*np.real(np.vdot(C*psi, d)))
    for l in range(p):
        d=-1j*mixer_deriv(states[l+1], N)
        for lp in range(l+1,p):
            d=phase(d, gammas[lp], C)
            d=mixer_apply(d, betas[lp], N)
        grads.append(2*np.real(np.vdot(C*psi, d)))
    return E, np.array(grads)

def run(graph, N, p, nsamp=300, seed=0):
    rng=np.random.default_rng(seed)
    edges = ladder_edges(N//2) if graph=='ladder' else cycle_edges(N)
    C=cost_vals(N,edges)
    allg=[]
    for _ in range(nsamp):
        betas=rng.uniform(0,2*np.pi,p); gammas=rng.uniform(0,2*np.pi,p)
        E,g=grad(betas,gammas,N,C)
        allg.append(g)
    G=np.array(allg)  # nsamp x 2p
    # per-parameter variance
    var=G.var(axis=0)
    return dict(graph=graph, N=N, p=p, var_mean=float(var.mean()), var_max=float(var.max()), var_min=float(var.min()),
                gnorm2=float(np.mean(np.sum(G*G,axis=1))))

if __name__=='__main__':
    import time, os
    t=time.time()
    res=[]
    for graph in ['cycle','ladder']:
        for p in [1,2,3,4]:
            for n in range(2,9):
                N = 2*n if graph=='ladder' else n
                if N>14: continue
                r=run(graph,N,p,nsamp=200)
                res.append(r)
                print(f"{graph:6s} N={N:2d} p={p} var_mean={r['var_mean']:.4g} var_max={r['var_max']:.4g} gnorm2={r['gnorm2']:.4g}")
    os.makedirs('ZeroGPU/results', exist_ok=True)
    json.dump(res, open('ZeroGPU/results/qaoa_shallow_ladder.json','w'), indent=1)
    print("time", time.time()-t)
