"""Standalone Python 3.10+ with NumPy. Set OPENBLAS_NUM_THREADS=1 if desired."""
import numpy as np
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Enable assertions")

def constants():
    t=F(6,5)
    assert (t+F(2,7))/(2+t)==F(13,28)
    assert (t+t*t/14)/(2+t)+t/8==t*F(13,28)
    assert min(1,1/t)*2*t/4==F(1,2)
    print("exact recurrence and prefactor PASS")

def basis(b,c):
    # small real cyclic space, first vector the uniform initial state
    a=[np.ones(len(c))/np.sqrt(len(c))]
    for u in a:
        for op in b,c:
            w=op@u
            for _ in range(2):
                for x in a:w-=x*(x@w)
            if np.linalg.norm(w)>1e-8:a.append(w/np.linalg.norm(w))
    return np.array(a).T

def verify(n,edges):
    m=len(edges)
    q=np.arange(2**n)
    B=np.zeros((len(q),len(q)))
    for i in range(n):B[q,q^(1<<i)]=1
    C=np.diag(sum(1-2*(((q>>i)^(q>>j))&1) for i,j in edges))
    u=basis(B,C)
    d=u.shape[1]
    c=u.T@C@u;b=u.T@B@u
    eye=np.eye(d)
    o=(c-eye*np.trace(c)/d)/m
    I=np.eye(d*d)
    S=I.reshape(d,d,d,d).swapaxes(0,1).reshape(d*d,d*d)
    J=(I+S)/2
    raw=np.kron(o,o);w=J@raw@J
    f=np.trace(o@o)/(d*(d+1))
    x=(o@o-eye*np.trace(o@o)/d)/(d+2)
    small=f*J+J@(np.kron(x,eye)+np.kron(eye,x))@J
    h=w-small
    assert np.linalg.norm(np.trace(h.reshape(d,d,d,d),axis1=1,axis2=3))<1e-10
    v=np.zeros_like(w);v[0,0]=1
    def ops(gen):
        ev,U=np.linalg.eigh(gen)
        assert np.max(abs(ev-np.rint(ev)))<1e-7
        ev=np.rint(ev); e=ev[:,None]+ev[None,:]
        V=np.kron(U,U)
        mask=(e.ravel()[:,None]==e.ravel()[None,:])
        def twirl(Y):
            return V@((V.T@Y@V)*mask)@V.T
        def deriv(Y):
            g=np.kron(gen,eye);j=np.kron(eye,gen)
            z=j@Y-Y@j
            return -twirl(g@z-z@g)
        # HS orthonormal basis for the twirled symmetric sector
        r,s=np.triu_indices(d)
        H=(V[:,r*d+s]+V[:,s*d+r])/np.sqrt(2+2*(r==s))
        l,k=np.where(e[r,s][:,None]==e[r,s][None,:])
        return twirl,deriv,(H[:,None,l]*H[None,:,k]).reshape(d**4,-1)
    P,dc,AP=ops(c);Q,db,AQ=ops(b)
    M=AQ.T@AP
    val,vec=np.linalg.eigh(M.T@M)
    eig=AP@vec
    coeff=(eig.T@v.ravel())*(eig.T@Q(h).ravel())
    # combine degenerate eigenvalues before taking the absolute value
    groups=[]
    for e in np.unique(np.round(val,9)):
        if e>1e-8:
            groups.append((e,coeff[abs(val-e)<1e-8].sum()))
    vis=[(e,a) for e,a in groups if abs(a)>1e-8]
    print("N, cyclic dim, max nonfixed symmetric eigenvalue, max visible harmonic, negative groups:",
          n,d,round(max(val[val<1-1e-8]),8),vis[-1] if vis else None,sum(a<0 for e,a in vis))
    y=v; derivatives=[]
    for p in range(1,13):
        derivatives=[Q(P(z)) for z in derivatives]+[Q(dc(y)),db(P(y))]
        y=Q(P(y))
        direct=(w*y).sum()
        pred=(small*y).sum()+np.dot(coeff,val**(p-1))
        assert abs(direct-pred)<2e-9
        assert abs((small*y).sum())<=3*np.linalg.norm(o,2)**2/d+1e-8
        grad=max((raw*z).sum() for z in derivatives)
        assert grad<=4*max(n,m)**2*direct+1e-8
        if len(edges)*2==4*n and all(sum(i in a for a in edges)==4 for i in range(n)):
            assert (raw*derivatives[0]).sum()>=0.5*(13/28)**(p-1)-1e-9
        if p in (1,4,12):print("  p, E centered-readout squared, max gradient variance",p,round(direct,10),round(grad,10))
if __name__=='__main__':
    constants()
    verify(4,[(0,1),(1,2),(0,2),(1,3)])
    for n in (5,6,7):
        verify(n,[(i,j) for i in range(n) for j in range(i) if n==5 or (i-j)%n in (1,2,n-1,n-2)])

def comparison_demo():
    # Directly propagate expected unitary products. Check the hybrid inequality.
    rng=np.random.default_rng(20261216)
    for _ in range(60):
        d=8
        y=rng.normal(size=d);y/=np.linalg.norm(y)
        v=y.copy(); err=0.; cost=0.; peak=0.
        for j in range(30):
            u,r=np.linalg.qr(rng.normal(size=(d,2)))
            theta=rng.uniform(0,.2)
            t=np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
            w=np.eye(d)+u@(t-np.eye(2))@u.T
            if j%3:
                a=.5*np.eye(d)+.25*(w+w.T)
                err+=y@(np.eye(d)-a)@y
                v=a@v
            else:
                cost+=np.linalg.norm(w@y-y)
                v=w@v
            peak=max(peak,2-2*y@v)
            assert np.sqrt(peak)<=2*np.sqrt(max(err,0))+3*cost+1e-7
    print("60 randomized comparison checks PASS")

def sign_and_multiplicity():
    for n in (2,3,4):
        mask=2**n-1
        def ip(a,b):
            return (((a>>n)&b&mask)^((b>>n)&a&mask)).bit_count()%2
        s=1
        anti=[a for a in range(4**n) if ip(s,a)]
        for p in range(1,4**n):
            if not ip(s,p):
                us=[a for a in anti if ip(a,p)]
                assert len(us)==len(anti)//(1 if p==s else 2)
                assert all((a^p) in anti for a in us)
    print("conditional multiplicities PASS")
if __name__=='__main__':
    comparison_demo()
    sign_and_multiplicity()
