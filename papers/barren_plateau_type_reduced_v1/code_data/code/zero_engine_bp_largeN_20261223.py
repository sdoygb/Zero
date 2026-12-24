"""Zero-theory large-N BP diagnostics: p=1 closed-form Fourier variance; p=2 torus QMC scaling."""
import sys,math,time,numpy as np
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_closedform_20261223 import p1_edge_cut
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
from zero_engine_datacenter_20261223 import torus_edges
from scipy.stats import qmc

def p1_var(n,M=32):
    # E1(n,beta,gamma)=m*cut_edge(d=4); use FFT grid MxM
    m=2*n*n; bs=np.linspace(0,2*np.pi,M,endpoint=False); gs=np.linspace(0,2*np.pi,M,endpoint=False)
    C=np.zeros((M,M))
    for i,b in enumerate(bs):
        for j,g in enumerate(gs): C[i,j]=m*p1_edge_cut(4,4,b,g)
    F=np.fft.fft2(C)/(M*M); kb=np.fft.fftfreq(M)*M; kg=np.fft.fftfreq(M)*M
    varC=float(np.sum(np.abs(F)**2)-abs(F[0,0])**2)
    vb=float(np.sum((kb[:,None]**2)*np.abs(F)**2)); vg=float(np.sum((kg[None,:]**2)*np.abs(F)**2))
    return varC,vb,vg
def p2_torus_qmc(n=6,n_samples=128,seed=20261223):
    N,edges=torus_edges(n,n);prep=prepare(N,edges,2)
    sampler=qmc.Sobol(d=4,scramble=True,seed=seed);u=sampler.random(n_samples)
    # use Zero beta period pi/2 for beta dims; gamma full 2pi
    ang=np.empty_like(u);ang[:,:2]=np.pi/2*u[:,:2];ang[:,2:]=2*np.pi*u[:,2:]
    grads=[];t0=time.time()
    for row in ang:
        v,g=eval_adjoint(prep,2,list(row[:2]),list(row[2:]));grads.append(g)
    grads=np.array(grads);dt=time.time()-t0
    var=grads.var(axis=0);nb=8;bs=n_samples//nb
    se=np.std([grads[i*bs:(i+1)*bs].var(axis=0) for i in range(nb)],axis=0)/np.sqrt(nb)
    return dt,var,se,len(edges)
if __name__=='__main__':
    print('p1 exact large-N grad variance from closed-form Fourier')
    for n in [6,10,20,50,100,200]:
        vc,vb,vg=p1_var(n);print(n,n*n,f'varC={vc:.6g}',f'varB={vb:.6g}',f'varG={vg:.6g}')
    t0=time.time();dt,var,se,m=p2_torus_qmc(6,128);print('p2 torus n6 qmc128',dt,'var',var,'se',se,'m',m)
    for n in [6,12,32,50,100,200]:
        scale=((2*n*n)/m)**2;print('p2 scaled N',n*n,'var*scale',var*scale)
