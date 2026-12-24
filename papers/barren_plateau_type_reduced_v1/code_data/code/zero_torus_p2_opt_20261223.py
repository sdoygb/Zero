"""Exact 4D torus p=2 polynomial: multi-start global optimization, Hessian, Lipschitz info."""
import sys,time,json,numpy as np
sys.path.append('.')
from scipy.optimize import minimize
z=np.load('zero_torus_p2_joint_spectrum_20261223.npz',allow_pickle=True);F=z['F'];M=[int(x) for x in z['M']];m=72
def wrap_modes(Mi):
    a=np.arange(Mi);w=np.where(a<Mi//2,a,a-Mi);w=np.where(w==-(Mi//2),Mi//2,w);return w
modes=[4*wrap_modes(Mi) for Mi in M]
def ev(th):
    es=[np.exp(1j*modes[a]*th[a]) for a in range(4)]
    A=np.tensordot(F,es[0],axes=([0],[0]));A=np.tensordot(A,es[1],axes=([0],[0]));A=np.tensordot(A,es[2],axes=([0],[0]))
    return float(np.real(np.dot(A,es[3])))
# precompute sparse coeff for gradient
Fm=np.meshgrid(*modes,indexing='ij');mask=np.abs(F)>1e-14;idx=np.where(mask)
k=np.stack([Fm[a][idx] for a in range(4)],axis=1).astype(float);c=F[idx];cg=1j*c[None,:]*k.T
def gr(th):
    e=np.exp(1j*(k@th));return np.real(cg@e)
if __name__=='__main__':
    rng=np.random.default_rng(20261223);vals=[];sol=[];t0=time.time()
    bounds=[(0,np.pi/2)]*4
    for s in range(120):
        x0=rng.uniform(0,np.pi/2,4)
        res=minimize(lambda x:-ev(x),x0,jac=lambda x:-gr(x),method='L-BFGS-B',bounds=bounds,options={'gtol':1e-12,'ftol':1e-15,'maxiter':200})
        vals.append(-res.fun);sol.append(res.x)
    vals=np.array(vals);best=vals.max();bestx=sol[int(vals.argmax())]
    print('120 starts time',time.time()-t0,'best',best,'x',bestx,'levels',sorted(set(np.round(vals,8))),flush=True)
    # min via maximizing -f (or minimize f)
    vmin=1e9;xmin=None
    for s in range(40):
        res=minimize(lambda x:ev(x),rng.uniform(0,np.pi/2,4),jac=lambda x:gr(x),method='L-BFGS-B',bounds=bounds,options={'gtol':1e-12,'ftol':1e-15,'maxiter':200})
        if res.fun<vmin:vmin=res.fun;xmin=res.x
    print('min',vmin,'x',xmin)
    # Hessian at best via finite differences of analytic gradient
    eps=1e-5;H=np.zeros((4,4))
    for j in range(4):
        xp=bestx.copy();xm=bestx.copy();xp[j]+=eps;xm[j]-=eps
        H[:,j]=(gr(xp)-gr(xm))/(2*eps)
    print('Hessian eig',np.linalg.eigvalsh(H),'H',H)
    # Lipschitz bounds from Fourier coeffs
    L=[float(np.sum(np.abs(Fm[j])*np.abs(F))) for j in range(4)]
    Ltot=sum(L)
    print('L_j',L,'L1',Ltot)
    # variance exact
    var_f=float(np.sum(np.abs(F)**2)-abs(F[(0,0,0,0)])**2)
    var_g=[float(np.sum((Fm[j]**2)*np.abs(F)**2)) for j in range(4)]
    print('var_f',var_f,'var_g',var_g)
    out={'best_per_edge':best,'best_x':bestx.tolist(),'min_per_edge':vmin,'min_x':xmin.tolist(),
         'levels':sorted(set(np.round(vals,8))),'level_counts':{str(v):int(np.sum(np.abs(vals-v)<1e-8)) for v in sorted(set(np.round(vals,8)))},
         'hessian_eigenvalues':np.linalg.eigvalsh(H).tolist(),'L_j':L,'L_total':Ltot,
         'var_f':var_f,'var_g':var_g,'var_f_p1':5/1024,'var_g_p1':[5/64,1/8],
         'total_var_energy_per_N2':4*var_f,'total_var_grad_per_N2':[4*x for x in var_g],
         'p1_total_var_energy_per_N2':4*5/1024,'p1_total_var_grad_per_N2':[4*(5/64),4*(1/8)]}
    json.dump(out,open('zero_torus_p2_opt_20261223.json','w'),indent=1)
