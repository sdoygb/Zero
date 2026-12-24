"""Multi-type ladder graphs: full 4D joint spectrum (ladder 2x3 N6, 2x4 N8) and type cross terms."""
import sys,time,json,numpy as np
sys.path.append('.')
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
def ladder(k):
    E=[]
    for i in range(k):
        E.append((2*i,2*i+1))
        if i<k-1: E+=[(2*i,2*i+2),(2*i+1,2*i+3)]
    return 2*k,sorted(E)
def eval_grid(N,edges,M,axes_periods):
    prep=prepare(N,edges,2);axes=[np.linspace(0,p,M[i],endpoint=False) for i,p in enumerate(axes_periods)]
    C=np.zeros(tuple(M));t=time.time()
    for i,b1 in enumerate(axes[0]):
        for j,b2 in enumerate(axes[1]):
            for l,g1 in enumerate(axes[2]):
                for q,g2 in enumerate(axes[3]):
                    val=0.0
                    for k,(E,obs,counts,dim) in prep.items():
                        B=E.shape[0];psi=np.ones((B,dim),dtype=complex)/np.sqrt(dim)
                        for lay in range(2):
                            psi*=np.exp(-1j*[g1,g2][lay]*E)
                            cc=np.cos([b1,b2][lay]);ss=np.sin([b1,b2][lay])
                            for qq in range(k):
                                step=1<<qq;block=step<<1;high=dim//block
                                a=psi.reshape(B,high,2,step);a0=a[:,:,0,:].copy();a1=a[:,:,1,:].copy()
                                a[:,:,0,:]=cc*a0-1j*ss*a1
                                a[:,:,1,:]=cc*a1-1j*ss*a0
                                psi=a.reshape(B,dim)
                        vals=np.sum(obs*np.abs(psi)**2,axis=1)
                        val+=float(np.dot(vals,counts))
                    C[i,j,l,q]=val
    F=np.fft.fftn(C)/C.size
    return C,F,time.time()-t
if __name__=='__main__':
    out={}
    # periods: beta pi/2, gamma 2pi (from slice scans)
    for k,M in [(3,[8,4,32,20]),(4,[8,4,36,20])]:
        N,edges=ladder(k);periods=[np.pi/2,np.pi/2,2*np.pi,2*np.pi]
        C,F,dt=eval_grid(N,edges,M,periods)
        freqs=[np.fft.fftfreq(M[i])*M[i]*(4 if i<2 else 1) for i in range(4)]
        grids=np.meshgrid(*freqs,indexing='ij')
        varj=[float(np.sum((grids[j]**2)*np.abs(F)**2)) for j in range(4)]
        nz=int(np.sum(np.abs(F)>1e-10))
        print(f'ladder2x{k} N={N} m={len(edges)} M={M} time={dt:.2f}s nz={nz} maxfreq={[int(max(abs(f))) for f in freqs]} var_grad_per? {varj}',flush=True)
        out[f'ladder2x{k}']={'N':N,'m':len(edges),'M':M,'time':dt,'nz':nz,'max_freq':[int(max(abs(f))) for f in freqs],'var_grad':varj}
        np.savez(f'zero_multitype_ladder{k}_20261223.npz',C=C,F=F,freqs=np.array(freqs,dtype=object),M=np.array(M))
    json.dump(out,open('zero_multitype_ladder_20261223.json','w'),indent=2)
