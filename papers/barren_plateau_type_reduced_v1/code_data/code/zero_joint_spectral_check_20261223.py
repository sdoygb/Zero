"""Joint 4-parameter Fourier check on C4 QAOA p=2 (full grid, own adjoint engine)."""
import sys,time,numpy as np,networkx as nx
sys.path.append('.')
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
N=4;edges=[(0,1),(1,2),(2,3),(3,0)];p=2
prep=prepare(N,edges,p)
Mb=8;Mg=16
bs=np.linspace(0,np.pi/2,Mb,endpoint=False);gs=np.linspace(0,2*np.pi,Mg,endpoint=False)
# tensor: shape (Mb,Mg,Mb,Mg) for beta1,gamma1,beta2,gamma2
C=np.zeros((Mb,Mg,Mb,Mg));der=np.zeros((4,Mb,Mg,Mb,Mg))
t0=time.time()
for ib1,b1 in enumerate(bs):
 for ig1,g1 in enumerate(gs):
  for ib2,b2 in enumerate(bs):
   for ig2,g2 in enumerate(gs):
    v,g=eval_adjoint(prep,p,[b1,b2],[g1,g2])
    C[ib1,ig1,ib2,ig2]=v
    der[:,ib1,ig1,ib2,ig2]=g
print('grid time',time.time()-t0)
# FFT coefficients; axes: 0,2 beta (period pi/2 -> physical freq 4*m), 1,3 gamma (period 2pi -> freq m)
F=np.fft.fftn(C)/(C.size)
kb=np.fft.fftfreq(Mb)*Mb*4; kg=np.fft.fftfreq(Mg)*Mg
freqs=[kb,kg,kb,kg]
# joint identity: Var[dc/dtheta_j]=sum_m m_j^2 |c_m|^2
for j in range(4):
 idx=np.zeros(4,dtype=int);idx[j]=1
 # broadcast frequency along axis j
 fr=freqs[j].reshape([-1 if ax==j else 1 for ax in range(4)])
 vf=np.sum((fr**2)*np.abs(F)**2)
 # direct average of gradient square over grid
 vg=np.mean(der[j]**2)
 print(j,'fourier var',float(vf),'grid mean g2',float(vg),'diff',float(abs(vf-vg)))
# slices vs full 4D average from grid (compare layer-pair slice averaged over other dims)
# full average variance of derivative e.g beta1: use grid mean g^2 (mean g ~0?)
print('C mean',C.mean(),'C var',C.var())
