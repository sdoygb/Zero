"""Complete chain tests: p=1 degree spectral predictor; torus p=2 N-independence; local PL/Hessian."""
import sys,math,time,numpy as np
sys.path.append('.')
from scipy.optimize import minimize
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
from zero_engine_datacenter_20261223 import torus_edges

def f1(d,b,g):
    return 0.5 - math.cos(2*b)*math.sin(2*b)*(math.cos(2*g)**(d-1))*math.sin(2*g)
def grad_f1(d,b,g):
    h=1e-6
    return np.array([(f1(d,b+h,g)-f1(d,b-h,g))/(2*h),(f1(d,b,g+h)-f1(d,b,g-h))/(2*h)])
def p1_family():
    print('p1 degree family (triangle-free d-regular)')
    rng=np.random.default_rng(20261223)
    for d in range(2,9):
        # optimize 20 random starts
        best=-1;vals=[]
        for _ in range(20):
            z0=rng.uniform(0,2*np.pi,2)
            res=minimize(lambda z: -f1(d,z[0],z[1]),z0,jac=lambda z: -grad_f1(d,z[0],z[1]),method='BFGS',options={'gtol':1e-9,'maxiter':100})
            vals.append(-res.fun);best=max(best,-res.fun)
        succ=sum(1 for v in vals if v>=best-1e-3)/len(vals)
        # Fourier grid variance via closed form (beta period pi/2, gamma 2pi)
        Mb,Mg=16,32
        C=np.array([[f1(d,b,g) for g in np.linspace(0,2*np.pi,Mg,endpoint=False)] for b in np.linspace(0,np.pi/2,Mb,endpoint=False)])
        F=np.fft.fft2(C)/(Mb*Mg);kb=np.fft.fftfreq(Mb)*Mb*4;kg=np.fft.fftfreq(Mg)*Mg
        vb=float(np.sum((kb[:,None]**2)*np.abs(F)**2));vg=float(np.sum((kg[None,:]**2)*np.abs(F)**2))
        nz=np.sum(np.abs(F)>1e-10)
        print(f' d={d} ratio={best:.6f} BFGS_succ={succ:.2f} dmax_beta=4? dmax_gamma={2*d} varC={float(C.var()):.5g} varB={vb:.5g} varG={vg:.5g} nzFourier={nz}')
if __name__=='__main__':
    p1_family()
    # torus p2 N=36 vs N=64: per-edge value/gradient scaling and one BFGS start
    for n in [6,8]:
        N,edges=torus_edges(n,n);prep=prepare(N,edges,2);m=len(edges)
        beta=[0.37,0.21];gam=[0.29,0.43];v,g=eval_adjoint(prep,2,beta,gam)
        print(f'torus {n}x{n}: N={N} m={m} value/m={v/m:.12f} grad/m={g/m}')
        t0=time.time()
        def obj(z):
            vv,gg=eval_adjoint(prep,2,list(z[:2]),list(z[2:]));return -vv,-np.array(gg)
        res=minimize(obj,[0.4,0.3,0.2,0.5],jac=True,method='BFGS',options={'gtol':1e-7,'maxiter':80})
        print('  BFGS one start best/m',-res.fun/m,'time',time.time()-t0,'nit',res.nit)
    # local Hessian at optimum for p1 torus d4 via finite diff of grad
    b,gam=0.0,0.0
    # find optimum from p1 closed form
    res=minimize(lambda z:-f1(4,z[0],z[1]),[0.4,0.3],jac=lambda z:-grad_f1(4,z[0],z[1]),method='BFGS')
    b,gam=res.x
    # finite difference Hessian of -f (maximization objective J=-f) or f; local concavity
    def f(b,g): return f1(4,b,g)/1.0
    eps=1e-4;H=np.zeros((2,2))
    for i in range(2):
        for j in range(2):
            def ev(x,y): return f(b+x,gam+y)
            H[i,j]=(ev(eps if i==0 else 0,eps if j==0 else 0)-ev(-eps if i==0 else 0,eps if j==0 else 0)-ev(eps if i==0 else 0,-eps if j==0 else 0)+ev(-eps if i==0 else 0,-eps if j==0 else 0))/(4*eps*eps)
    print('p1 torus d4 optimum ratio',f(b,gam),'theta',b,gam,'Hessian eigenvalues',np.linalg.eigvalsh(H))
