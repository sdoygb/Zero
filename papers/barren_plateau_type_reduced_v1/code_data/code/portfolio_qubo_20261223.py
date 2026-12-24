"""Real 12-stock portfolio QUBO from Yahoo daily prices (2025-2026 one-year), QAOA exact brute force."""
import sys,time,itertools,numpy as np
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_qubo_fast_20261222 import qval_grad
from lcqaoa import WeightedGraph,lightcone_gradient_adjoint
# load data
D=np.genfromtxt('portfolio_prices_20261223.csv',delimiter=',',names=True)
names=list(D.dtype.names)[1:]
P=np.column_stack([D[n] for n in names])
R=np.diff(np.log(P),axis=0)
mu=R.mean(axis=0)*252
cov=np.cov(R.T)*252
N=len(names); K=6
gamma_risk=1.0; lam=5.0
# QUBO f=sum_ij edges w x_i x_j + sum h_i x_i (ignore const)
edges=[]; fields=[]; const=0.0
for i in range(N):
 h=gamma_risk*cov[i,i]-mu[i]+lam*(1-2*K)
 fields.append((i,float(h)))
for i in range(N):
 for j in range(i+1,N):
  w=2*gamma_risk*cov[i,j]+2*lam
  edges.append((i,j,float(w)))
# evaluate bits
def qval(bits):
 x=np.array(bits); return float(x@(gamma_risk*cov)@x - mu@x + lam*(x.sum()-K)**2)
allb=[tuple((s>>i)&1 for i in range(N)) for s in range(1<<N)]
vals=np.array([qval(b) for b in allb]); best=vals.min(); bestb=allb[vals.argmin()]
print('N',N,'K',K,'best',best,'best assets',[names[i] for i,b in enumerate(bestb) if b],'selected',sum(bestb))
print('mu range',mu.min(),mu.max(),'diag cov range',np.diag(cov).min(),np.diag(cov).max())
# QUBO check with engine
betas=[0.37,0.21];gammas=[0.29,0.43]
t0=time.time();vq,gq,ng=qval_grad(N,edges,fields,2,betas,gammas);t1=time.time()
# Note qval_grad objective is spin terms from QUBO incl const? it returns const+v; const from qubo_spin_terms includes QUBO const but not our K^2; compare with qval at uniform? 
print('engine prepared groups',ng,'time',t1-t0,'value',vq)
# LC graph
lc=WeightedGraph(n=N,edges=tuple(edges),fields=tuple(fields),objective='qubo')
t2=time.time();gr=lightcone_gradient_adjoint(lc,gammas,betas,p=2,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64);t3=time.time()
print('LC value',gr.value,'time',t3-t2,'status',gr.status)
