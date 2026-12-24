"""Full 4D joint Fourier spectrum of torus 6x6 p=2 per-edge function (period pi/2 all axes)."""
import sys,time,json,numpy as np
sys.path.append('.')
from zero_engine_adjoint_grad_20261222 import prepare,mixer
from zero_engine_datacenter_20261223 import torus_edges
N,edges=torus_edges(6,6);prep=prepare(N,edges,2);m=len(edges)
k=next(iter(prep));E,obs,counts,dim=prep[k];E=E[0];obs=obs[0]
def eval_value(betas,gammas):
    psi=np.ones(dim,dtype=complex)/np.sqrt(dim)
    for l in range(2):
        psi*=np.exp(-1j*gammas[l]*E)
        c=np.cos(betas[l]);s=np.sin(betas[l])
        for q in range(k):
            step=1<<q;block=step<<1;high=dim//block
            a=psi.reshape(high,2,step)
            a0=a[:,0,:].copy();a1=a[:,1,:].copy()
            a[:,0,:]=c*a0-1j*s*a1
            a[:,1,:]=-1j*s*a0+c*a1
            psi=a.reshape(dim)
    return float(np.sum(obs*np.abs(psi)**2))
# axes order: beta1,beta2,gamma1,gamma2; sizes chosen from 1D support scans
M=[8,4,18,8]; per=[np.pi/2]*4
axes=[np.linspace(0,p,M[i],endpoint=False) for i,p in enumerate(per)]
C=np.zeros(tuple(M));t0=time.time();cnt=0
for i,b1 in enumerate(axes[0]):
 for j,b2 in enumerate(axes[1]):
  for l,g1 in enumerate(axes[2]):
   for q,g2 in enumerate(axes[3]):
    idx=(i,j,l,q); partner=tuple((-x)%M[a] for a,x in enumerate(idx))
    if idx>partner: continue
    val=eval_value([b1,b2],[g1,g2])/m
    C[i,j,l,q]=val; C[partner]=val
    cnt+=1
    if cnt%500==0: print('progress',cnt,'/',(np.prod(M)+1)//2,'elapsed',time.time()-t0,flush=True)
print('grid done',time.time()-t0,flush=True)
F=np.fft.fftn(C)/C.size
# physical frequencies: k_axis = 4 * fftfreq(M)*M for all axes (period pi/2)
freqs=[]
for i,Mi in enumerate(M):
    idx=np.fft.fftfreq(Mi)*Mi
    freqs.append((4*idx).astype(int))
np.savez('zero_torus_p2_joint_spectrum_20261223.npz',C=C,F=F,freqs=np.array(freqs,dtype=object),M=np.array(M))
# summary: non-negligible coefficients and max freq indices
mask=np.abs(F)>1e-10
idx=np.argwhere(mask)
maxf=[int(max(abs(np.take(freqs[a], idx[:,a])))) if len(idx) else 0 for a in range(4)]
print('nonzero coeff',len(idx),'max physical freq per axis',maxf,flush=True)
# slice check: compare 2D slices vs full-4D mean variance of gradient? report coefficient stats
result={'grid':C.tolist() if False else None,'M':M,'max_freq':maxf,'nonzero':int(len(idx)),'grid_time':time.time()-t0,
        'coefficients':None}
with open('zero_torus_p2_joint_spectrum_20261223.json','w') as f:
    json.dump({'M':M,'max_freq':maxf,'nonzero':int(len(idx)),'grid_time':time.time()-t0},f,indent=2)
