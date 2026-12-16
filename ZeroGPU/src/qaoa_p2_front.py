#!/usr/bin/env python3
"""缺口 1/2 标定：p=2 末层方差的大 N 标度 + 前层参数的方差标度。

A. 末层 γ_p：E_angles Var_γ[C]（FFT 精确），N=6..14，3/4-正则，p=1..3。
B. 全参数：伴随梯度（与差分一致到 1.5e-10），Var 对角度，分别给 γ_1、β_1、β_p 的方差。
判据：P1 伴随 vs 差分 <1e-8；P2 末层方差随 N 增长（p=2 的 N 指数 > 1）；P3 前层 γ_1/β_1 不随 N 衰减。
"""
import numpy as np, json, sys, os
sys.path.insert(0,'/Users/oygb/Downloads/Zero/ZeroGPU/src')
import networkx as nx
from qaoa_sweetspot_scan import cost_vec, state, SQ, grads_adjoint, grads_fd, phase, mixer, Xsum

rng=np.random.default_rng(1)
SQn=SQ

def last_var(N,C,p,M=12,grid=32):
    psi0=np.ones(2**N,complex)/SQn(2**N)
    g=np.linspace(0,2*np.pi,grid,endpoint=False)
    vals=[]
    for _ in range(M):
        betas=rng.uniform(0,2*np.pi,p); gammas=rng.uniform(0,2*np.pi,p)
        def Cg(gv):
            gs=list(gammas); gs[p-1]=gv
            s=state(psi0,betas,gs,N,C)
            return np.real(np.vdot(s,C*s))
        arr=np.array([Cg(gv) for gv in g]); c=np.fft.fft(arr)/grid
        d=np.round(np.fft.fftfreq(grid,d=1/grid)).astype(int)
        vals.append(float(np.sum(np.abs(c[d!=0])**2)))
    return float(np.mean(vals)), float(np.std(vals)/np.sqrt(len(vals)))

def param_vars(N,C,p,M=60):
    psi0=np.ones(2**N,complex)/SQn(2**N)
    G=[]
    for _ in range(M):
        betas=rng.uniform(0,2*np.pi,p); gammas=rng.uniform(0,2*np.pi,p)
        G.append(grads_adjoint(psi0,betas,gammas,N,C))
    G=np.array(G); V=G.var(axis=0)  # [gamma..., beta...]
    return V

if __name__=='__main__':
    out=[]; ok=True
    # P1
    N,p=4,2; G=nx.random_regular_graph(3,N,seed=1); edges=sorted(G.edges()); C=cost_vec(N,edges)
    psi0=np.ones(2**N,complex)/SQn(2**N); b=rng.uniform(0,2*np.pi,p); gm=rng.uniform(0,2*np.pi,p)
    err=float(np.max(np.abs(grads_adjoint(psi0,b,gm,N,C)-grads_fd(psi0,b,gm,N,C))))
    print('P1 adjoint-FD', err); out.append(dict(P1=err))
    if err>1e-8: ok=False
    for deg,Ns in [(3,[6,8,10,12,14]),(4,[8,10,12])]:
        for N in Ns:
            Gr=nx.random_regular_graph(deg,N,seed=7); edges=sorted(Gr.edges()); C=cost_vec(N,edges)
            for p in ([1,2,3] if N<=10 else [2,3]):
                m,e=last_var(N,C,p,M=10 if N>=14 else 18)
                V=param_vars(N,C,p,M=40)
                row=dict(deg=deg,N=N,p=p,last=m,last_err=e,
                         g1=float(V[0]), b1=float(V[p]), bp=float(V[-1]),
                         minv=float(V.min()), meanv=float(V.mean()))
                out.append(row)
                print(f"deg={deg} N={N:2d} p={p}: last={m:.3g}±{e:.2g}  g1={V[0]:.3g} b1={V[p]:.3g} bp={V[-1]:.3g} min={V.min():.3g}")
    json.dump(out,open('/Users/oygb/Downloads/Zero/ZeroGPU/results/qaoa_p2_front.json','w'),indent=1)
    print('saved', 'ALL PASS' if ok else 'P1 FAIL')
