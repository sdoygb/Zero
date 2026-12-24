"""Exact wrapped 4D trigonometric polynomial for torus p=2 per-edge landscape: eval, analytic grad, exact variances."""
import sys,time,json,numpy as np
sys.path.append('.')
z=np.load('zero_torus_p2_joint_spectrum_20261223.npz',allow_pickle=True)
F=z['F'];M=[int(x) for x in z['M']];m=72
def wrap_modes(Mi):
    a=np.arange(Mi);w=np.where(a<Mi//2,a,a-Mi);w=np.where(w==-(Mi//2),Mi//2,w);return w
modes=[4*wrap_modes(Mi) for Mi in M]
Fm=np.meshgrid(*modes,indexing='ij')
mask=np.abs(F)>1e-14; idx=np.where(mask)
k=np.stack([Fm[a][idx] for a in range(4)],axis=1).astype(float)
c=F[idx]; cg=1j*c[None,:]*k.T
# tensor contraction value
def value(th):
    es=[np.exp(1j*modes[a]*th[a]) for a in range(4)]
    A=np.tensordot(F,es[0],axes=([0],[0]));A=np.tensordot(A,es[1],axes=([0],[0]))
    A=np.tensordot(A,es[2],axes=([0],[0]));return float(np.real(np.dot(A,es[3])))
def grad(th):
    e=np.exp(1j*(k@th));return np.real(cg@e)
if __name__=='__main__':
    rng=np.random.default_rng(20261223)
    # verification against direct engine at off-grid points
    from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
    from zero_engine_datacenter_20261223 import torus_edges
    N,edges=torus_edges(6,6);prep=prepare(N,edges,2);m0=len(edges);errs=[];gerrs=[]
    for _ in range(5):
        th=rng.uniform(0,2*np.pi,4);ve,ge=eval_adjoint(prep,2,list(th[:2]),list(th[2:]))
        errs.append(abs(value(th)-ve/m0));gerrs.append(float(np.max(np.abs(grad(th)-ge/m0))))
    th=rng.uniform(0,2*np.pi,4)
    def bench(fn,n=1000):
        t=time.perf_counter()
        for _ in range(n): r=fn(th)
        return (time.perf_counter()-t)/n*1e6,r
    v_us,v=bench(value);g_us,g=bench(grad)
    var_f=float(np.sum(np.abs(F)**2)-abs(F[(0,0,0,0)])**2)
    var_g=[float(np.sum((Fm[j]**2)*np.abs(F)**2)) for j in range(4)]
    out={'M':M,'modes':[list(map(int,x)) for x in modes],'nonzero_coeff':int(len(c)),
         'reconstruction_max_abs_err':float(max(errs)),'gradient_max_abs_err':float(max(gerrs)),
         'value_us':v_us,'grad_us':g_us,'mean_f':float(np.real(F[(0,0,0,0)])),
         'var_f':var_f,'var_g':var_g,'wrap_rule':'m -> (-M/2, M/2] (even M: -M/2 mapped to +M/2)',
         'total_N2_coeff_energy':4*var_f,'total_N2_coeff_grad':[4*x for x in var_g],
         'p1_total_N2_coeff':{'energy':5/256,'beta':5/16,'gamma':1/2}}
    json.dump(out,open('zero_torus_p2_poly_20261223.json','w'),indent=1)
    print(json.dumps(out,indent=1))
