#!/usr/bin/env python3
"""Figures for the Spectral Sandwich paper (fig1-fig4)."""
import numpy as np, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,'/Users/oygb/Downloads/Zero/ZeroGPU/src')
import networkx as nx
from qaoa_sweetspot_scan import cost_vec, SQ, phase, mixer
rng=np.random.default_rng(42)

def F_exact_cycle(N,C,psi):
    s=1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1)
    idx=np.arange(2**N); b={4:0j,-4:0j}; g={4:0j,-4:0j}
    for i in range(N):
        j=(i+1)%N; Ce=s[:,i]*s[:,j]
        for flip in (1<<i,1<<j):
            k=idx^flip; dC=C[k]-C; coh=np.conj(psi)*psi[k]
            for sg in (4,-4):
                m=np.where(dC==sg)[0]; b[sg]+=np.sum(coh[m]*(-1j*Ce[m]))
        k=idx^(1<<i)^(1<<j); dC=C[k]-C; coh=np.conj(psi)*psi[k]
        for sg in (4,-4):
            m=np.where(dC==sg)[0]; g[sg]+=np.sum(coh[m]*(-Ce[m]))
    return (abs(b[4])**2+abs(b[-4])**2+3*abs(g[4])**2+3*abs(g[-4])**2)/8

def st(N,C,bs,gs):
    psi=np.ones(2**N,complex)/SQ(2**N)
    for b,g in zip(bs,gs): psi=phase(psi,g,C); psi=mixer(psi,b,N)
    return psi

N=10; G=nx.cycle_graph(N); edges=sorted(G.edges()); C=cost_vec(N,edges)
b1=np.linspace(0,2*np.pi,200)
Fb=np.array([F_exact_cycle(N,C,st(N,C,[x],[0.3])) for x in b1])
mean=Fb.mean()
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(b1/np.pi,Fb,lw=1.6,label=r'$F(\beta_1)$ at $\gamma_1=0.3$ (exact)')
ax.axhline(mean,ls='--',color='C3',label=r'$\mathbb{E}_{\beta_1}F$')
ax.axvline(0.5,ls=':',color='k',label=r'$\beta_1=\pi/2$ (phase-state point)')
ax.axhline(N*N/16,ls='-.',color='C2',lw=0.9,label=r'$F(\pi/2)=N^2/16$')
ax.set_xlabel(r'$\beta_1/\pi$'); ax.set_ylabel(r'$F=\mathbb{E}_{\beta_2}\mathrm{Var}_{\gamma_2}[C]$')
ax.set_title(f'Cycle, $N={N}$, $p=2$'); ax.legend(fontsize=7); fig.tight_layout()
fig.savefig('fig1.png',dpi=160)

Ns=[6,8,10,12,14]; EF=[]; FB=[]
for n in Ns:
    G=nx.cycle_graph(n); E=sorted(G.edges()); C=cost_vec(n,E)
    vals=[F_exact_cycle(n,C,st(n,C,rng.uniform(0,2*np.pi,2),rng.uniform(0,2*np.pi,2))) for _ in range(200)]
    EF.append(np.mean(vals)); FB.append(n*n/(16*(2*n+1)))
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.loglog(Ns,EF,'o-',label=r'$\mathbb{E}F$ (exact, cycle)')
ax.loglog(Ns,FB,'s--',label=r'Fejér bound $N^2/[16(2N+1)]$')
ax.loglog(Ns,[n*n/16 for n in Ns],'^:',label=r'$F(\pi/2)=N^2/16$')
ax.set_xlabel('$N$'); ax.set_ylabel('variance'); ax.legend(fontsize=8)
ax.set_title('Cycle, $p=2$: bound vs. exact average'); fig.tight_layout()
fig.savefig('fig2.png',dpi=160)

G=nx.cycle_graph(N); edges=sorted(G.edges()); C=cost_vec(N,edges)
vals=[]
for _ in range(600):
    vals.append(F_exact_cycle(N,C,st(N,C,rng.uniform(0,2*np.pi,2),rng.uniform(0,2*np.pi,2))))
vals=np.array(vals); m=vals.mean()
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.hist(vals,bins=30,color='C0',alpha=0.8)
ax.axvline(m,ls='--',color='C3',label=r'$\mathbb{E}F$')
ax.axvline(m/2,ls=':',color='k',label=r'$\mathbb{E}F/2$ (Paley–Zygmund)')
ax.set_xlabel('$F$'); ax.set_ylabel('counts'); ax.legend(fontsize=8)
ax.set_title(f'Distribution of $F$ over angles (cycle $N={N}$, $p=2$)'); fig.tight_layout()
fig.savefig('fig3.png',dpi=160)

fig,axs=plt.subplots(1,2,figsize=(8.6,3.2))
Ns2=[6,8,10,12]; r2=[0.849,0.801,0.799,0.769]; r3=[0.943,0.878,0.883,0.835]
axs[0].plot(Ns2,r2,'o-',label='QAOA $p=2$')
axs[0].plot(Ns2,r3,'s-',label='QAOA $p=3$')
axs[0].axhline(0.87856,ls='--',color='C3',label='GW 0.87856')
axs[0].axhline(0.9326,ls=':',color='C2',label='cubic SDP 0.9326')
axs[0].set_xlabel('$N$'); axs[0].set_ylabel('approximation ratio'); axs[0].legend(fontsize=7)
axs[0].set_title('3-regular MaxCut ratios (brute-force optimum)')
ps=[1,2,3]
for Nv,succ in zip([6,8,10],[[0.92,0.28,0.18],[0.95,0.35,0.13],[0.93,0.28,0.18]]):
    axs[1].plot(ps,succ,'o-',label=f'$N={Nv}$')
axs[1].set_xlabel('$p$'); axs[1].set_ylabel('basin success fraction'); axs[1].legend(fontsize=8)
axs[1].set_title('Multistart BFGS basins (3-regular)')
fig.tight_layout(); fig.savefig('fig4.png',dpi=160)
print('figures written')
