"""Real 12-stock portfolio QUBO: exact classical brute force + QAOA p=2 optimization."""
import sys,time,itertools,numpy as np
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_qubo_fast_20261222 import qval_grad
from scipy.optimize import minimize
D=np.genfromtxt('portfolio_prices_20261223.csv',delimiter=',',names=True)
names=list(D.dtype.names)[1:];P=np.column_stack([D[n] for n in names]);R=np.diff(np.log(P),axis=0)
mu=R.mean(axis=0)*252;cov=np.cov(R.T)*252;N=len(names);K=6;gr=1.0;lam=5.0
edges=[];fields=[]
for i in range(N): fields.append((i,float(gr*cov[i,i]-mu[i]+lam*(1-2*K))))
for i in range(N):
 for j in range(i+1,N): edges.append((i,j,float(2*gr*cov[i,j]+2*lam)))
const=lam*K*K
def qval_bits(s):
 b=np.array([(s>>i)&1 for i in range(N)],float)
 return float(b@(gr*cov)@b - mu@b + lam*(b.sum()-K)**2)
vals=np.array([qval_bits(s) for s in range(1<<N)]); Emin=vals.min();Emax=vals.max();best_s=vals.argmin()
print('classical Emin',Emin,'Emax',Emax,'best assets',[names[i] for i in range(N) if (best_s>>i)&1])
def obj(z):
 betas=list(z[:2]);gammas=list(z[2:])
 v,g,_=qval_grad(N,edges,fields,2,betas,gammas)
 # v = <QUBO graph> = qval - const; add const to compare; gradient order [beta1,beta2,gamma1,gamma2]
 return v+const, np.array(g)
t0=time.time();rng=np.random.default_rng(20261223);best=(1e9,None)
for k in range(2):
 z0=rng.uniform(0,2*np.pi,4)
 res=minimize(obj,z0,jac=True,method='L-BFGS-B',options={'maxiter':25,'ftol':1e-9})
 print('start',k,'E',res.fun,'x',res.x,'nit',res.nit)
 if res.fun<best[0]: best=(res.fun,res.x)
print('best QAOA E',best[0],'time',time.time()-t0)
# approx ratio if Emin<Emax
print('approx ratio (E_QAOA-Emax)/(Emin-Emax)',(best[0]-Emax)/(Emin-Emax))
