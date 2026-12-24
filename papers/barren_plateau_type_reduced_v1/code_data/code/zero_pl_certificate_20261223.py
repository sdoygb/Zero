"""Local strong-concavity/PL certificate from Fourier coefficients + Hessian at optimum."""
import sys,math,numpy as np
sys.path.append('.')
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
from zero_engine_datacenter_20261223 import torus_edges
from scipy.optimize import minimize

def cert_from_grid(C, freqs, Hneg): # C grid shape, freqs list arrays per axis (physical), Hneg = -Hessian at optimum
    F=np.fft.fftn(C)/C.size
    # compute M3 upper bound sum |m|^3 |F|, multi-index Euclidean
    grids=np.meshgrid(*freqs,indexing='ij')
    m2=sum(g**2 for g in grids)
    M3=float(np.sum(m2**1.5*np.abs(F)))
    mu=float(np.min(np.linalg.eigvalsh(Hneg)))
    r=mu/M3 if M3>0 else float('inf')
    mu_local=mu-M3*r*0.5 # choose ball r/2
    return float(M3),mu,r,mu_local
def f1(d,b,g): return 0.5-math.cos(2*b)*math.sin(2*b)*(math.cos(2*g)**(d-1))*math.sin(2*g)
# p1 torus d4
Mb,Mg=16,32
bs=np.linspace(0,np.pi/2,Mb,endpoint=False);gs=np.linspace(0,2*np.pi,Mg,endpoint=False)
C=np.array([[f1(4,b,g) for g in gs] for b in bs])
freqs=[np.fft.fftfreq(Mb)*Mb*4,np.fft.fftfreq(Mg)*Mg]
# H at optimum normalized f: from earlier computed exact negatives
Hneg=np.array([[2.59807618,0.0],[0.0,5.19615222]])
print('p1 torus d4',cert_from_grid(C,freqs,Hneg))
# C4 p2 full grid
N=4;edges=[(0,1),(1,2),(2,3),(3,0)];prep=prepare(N,edges,2)
# use periods pi/2 all axes? validate: use [0,pi/2) with M=8? frequencies from earlier p2 C4: beta/gamma? gamma period earlier full2pi but likely pi/2; use full 2pi for gamma safe
Mb,Mg=8,16
bs=np.linspace(0,np.pi/2,Mb,endpoint=False);gs=np.linspace(0,2*np.pi,Mg,endpoint=False)
C=np.zeros((Mb,Mg,Mb,Mg))
for i,b1 in enumerate(bs):
 for j,g1 in enumerate(gs):
  for k,b2 in enumerate(bs):
   for l,g2 in enumerate(gs):
    v,g=eval_adjoint(prep,2,[b1,b2],[g1,g2]);C[i,j,k,l]=v
freqs=[np.fft.fftfreq(Mb)*Mb*4,np.fft.fftfreq(Mg)*Mg,np.fft.fftfreq(Mb)*Mb*4,np.fft.fftfreq(Mg)*Mg]
# Hessian of -C at optimum from earlier
Hneg=np.diag([7.43564928,19.19470077,25.11542589,34.91675899])
print('C4 p2',cert_from_grid(C,freqs,Hneg))
