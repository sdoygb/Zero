"""Independent NumPy checks for Zb295. Python 3.10+. OPENBLAS_NUM_THREADS=1 recommended."""
import numpy as np
if not __debug__:raise RuntimeError("Enable assertions")
def cyclic(n,edges):
    q=np.arange(1<<n)
    B=np.zeros((len(q),len(q)))
    for i in range(n):B[q,q^(1<<i)]=1
    C=np.diag(sum(1-2*(((q>>i)^(q>>j))&1) for i,j in edges))
    a=[np.ones(len(q))/np.sqrt(len(q))]
    for u in a:
        for op in (B,C):
            y=op@u
            for _ in range(2):
                for x in a:y-=x*(x@y)
            if np.linalg.norm(y)>1e-8:a.append(y/np.linalg.norm(y))
    W=np.array(a).T
    return W.T@B@W,W.T@C@W

def transfer(G):
    d=len(G);I=np.eye(d)
    h,U=np.linalg.eigh(G)
    assert max(abs(h-np.rint(h)))<1e-7
    h=np.rint(h)
    V=np.kron(U,U)
    e=(h[:,None]+h[None,:]).ravel()
    l,r=np.where(e[:,None]==e[None,:])
    Z=(V[:,None,l]*V[None,:,r]).reshape(d**4,-1)
    # Full twirl and the twirl with a derivative on each copy
    diff=np.repeat(h,d)
    freq2=(diff[l]-diff[r])**2
    return Z@Z.T,(Z*freq2)@Z.T

def basis(d):
    out=[]
    for i in range(1,d):
        v=np.zeros(d);v[:i]=1;v[i]=-i
        out.append(np.diag(v/np.linalg.norm(v)))
    for i in range(d):
        for j in range(i):
            x=np.zeros((d,d),complex);x[i,j]=1/np.sqrt(2)
            out.extend([x+x.T,1j*(x-x.T)])
    return np.array(out)

def map_on_ops(G,H):
    d=len(G);r=len(H)
    E,V=np.linalg.eigh(G)
    assert np.max(abs(E-np.rint(E)))<1e-7
    E=np.rint(E)
    Y=V.T@H@V
    # ad_G as generator on Hermitian coordinates
    W=H.conj().reshape(r,-1)
    K=(W@(-1j*(G@H-H@G)).reshape(r,-1).T).real
    assert np.max(abs(K.T+K))<1e-8
    # complex Fourier coefficients of real representation of e^{-itG}
    freq=E[:,None]-E[None,:]
    proj=np.zeros((r*r,r*r),complex)
    for h in np.unique(freq):
        A=(V@(Y*(freq==h))@V.T).reshape(r,-1)
        L=W@A.T
        proj+=np.kron(L,L.conj())
    assert np.max(abs(proj.imag))<1e-8
    return K,proj.real

def eig(x):
    n=round(np.sqrt(x.size));a=x.reshape(n,n)
    assert np.max(abs(a-a.T))<1e-7
    ev=np.linalg.eigvalsh(a)
    assert ev.min()>-1e-7
    return ev[::-1]

def check(n,edges,J=3):
    b,c=cyclic(n,edges);m=len(edges);d=len(c)
    H=basis(d);r=d*d-1
    v=H[:,0,0].real
    o=c/m-np.trace(c/m)*np.eye(d)/d
    w=np.einsum('ijk,kj->i',H,o).real
    X=np.outer(v,v).ravel();Y=np.outer(w,w).ravel()
    kc,P=map_on_ops(c,H);kb,Q=map_on_ops(b,H)
    T=Q@P
    L=[T@np.kron(kc,kc),np.kron(kb,kb)@T]
    P0,D0=transfer(c);Q0,E0=transfer(b)
    old=Q0@P0
    layers=[Q0@D0,E0@P0]
    # For the derivative compare to full tensor observable, not its symmetric compression
    raw=np.kron(c/m,c/m).ravel()
    init=np.eye(1,d**4)[0]
    def series(U,z,steps):
        out=[z]
        for _ in range(steps-1):out.append(U@out[-1])
        return np.array(out)
    A=series(T,X,345);B=series(T.T,Y,345)
    Ao=series(old,init,13);Bo=series(old.T,raw,13)
    rates=1-2.**(-np.arange(J+1))
    def avg(U,z):
        return sum((1-q)*np.linalg.solve(np.eye(len(U))-q*U,z) for q in rates)/len(rates)
    av=avg(T,X);bv=avg(T.T,Y)
    weights=np.mean([(1-q)*q**np.arange(320) for q in rates],axis=0)
    grid=np.outer(weights,weights)
    err=0.;first=[];rows=np.add.outer(np.arange(13),np.arange(13))
    for M,M0 in zip(L,layers):
        f=B@M@A.T
        assert f.min()>-1e-8
        err=max(err,np.max(abs(f[:13,:13]-Bo@M0@Ao.T)))
        first.append(f[:13,:13])
    print("N, cyclic d, independent gradient max error:",n,d,err)
    assert err<1e-8
    for j in (0,1,2,4,6,12):
        aj=np.linalg.matrix_power(T,j)@av;bj=np.linalg.matrix_power(T.T,j)@bv
        for z in (aj,bj,av,bv):eig(z)
        cert=0.
        for M in L:
            f=B@M@A.T
            fast=(bv@M@aj+bj@M@av)
            direct=(grid*(f[:320,j:320+j]+f[j:320+j,:320])).sum()
            assert abs(fast-direct)<1e-8
            cert+=fast/4
        sx=eig(A[j]);sy=eig(B[j])
        envelope=sx@sy
        collision=np.linalg.norm(sx)*np.linalg.norm(sy)
        assert envelope<=collision+1e-8
        fmax=max(z[rows>=2*j].max() for z in first)
        assert fmax<=4*max(n,m)**2*envelope+1e-7
        assert max(B[j:]@X if j==0 else B[j:]@A[j])<=envelope+1e-7
        if j in (1,4,12):
            print("r, shifted avg, sorted bound, collision bound, second moment at 2r",
                  j,*[round(a,9) for a in (cert,envelope,collision,B[j]@A[j])])

if __name__=='__main__':
    check(3,[(0,1),(1,2)])
    check(5,[(i,j) for i in range(5) for j in range(i)])
    check(4,[(0,1),(1,2),(2,3),(3,0)])
    check(6,[(i,j) for i in range(6) for j in range(i) if i-j!=3])

def approximate_power(A,z,r,K):
    # Positive Chebyshev coefficients. Work in floating point for the test only.
    from math import comb
    coeff=[(1 if j==0 else 2)*(comb(2*r,r+j)/4**r) for j in range(K+1)]
    Z=2*A-np.eye(len(A));x=z.copy(); y=Z@z
    f=coeff[0]*x
    for j in range(1,K+1):
        f+=coeff[j]*y
        x,y=y,2*(Z@y)-x
    return f

def filters():
    rng=np.random.default_rng(71)
    r=512;K=84;epsilon=2*np.exp(-K*K/r)
    maxerr=0.
    for i in range(8):
        U=np.linalg.qr(rng.normal(size=(32,32)))[0]
        vals=np.r_[rng.random(26),0.,0.98,.99,.999,.999999,1.]
        A=(U*vals)@U.T
        z=rng.normal(size=32);z/=np.linalg.norm(z)
        approx=approximate_power(A,z,r,K)
        err=np.linalg.norm(approx-np.linalg.matrix_power(A,r)@z)
        maxerr=max(err,maxerr)
        assert err<epsilon
    print('Chebyshev test: r, K, max error, bound',r,K,maxerr,epsilon)
    n=4
    B,C=cyclic(n,[(0,1),(1,2),(2,3),(3,0)])
    H=basis(len(B))
    _,P=map_on_ops(C,H);_,Q=map_on_ops(B,H)
    A=P@Q@P
    z=np.outer(H[:,0,0].real,H[:,0,0].real).ravel()
    z=P@z
    err=np.linalg.norm(approximate_power(A,z,r,K)-np.linalg.matrix_power(A,r)@z)
    assert err<epsilon*np.linalg.norm(z)
    print('cycle 4 compressed transfer error',err)
if __name__=='__main__':filters()

# Exact integer histograms at the head of the original chain.
def block(n, data):
    a = [set() for _ in range(n)]
    for edge in data.split():
        i,j = map(int, edge.split('-'))
        assert 0<=i<j<n and j not in a[i]
        a[i].add(j)
        a[j].add(i)
    assert all(len(s)==4 for s in a)
    return a

H = block(20, "0-3 0-10 0-17 0-19 1-4 1-5 1-10 1-17 2-3 2-10 2-11 2-16 3-7 3-8 4-7 4-13 4-17 5-10 5-12 5-19 6-9 6-11 6-13 6-14 7-8 7-16 8-18 8-19 9-11 9-13 9-18 11-14 12-16 12-18 12-19 13-15 14-15 14-16 15-17 15-18")
G = block(12, "0-2 0-5 0-7 0-10 1-2 1-4 1-6 1-9 2-3 2-8 3-5 3-8 3-10 4-7 4-8 4-11 5-6 5-11 6-7 6-8 7-9 9-10 9-11 10-11")
C = block(12, "0-1 0-2 0-6 0-9 1-3 1-4 1-11 2-3 2-5 2-6 3-8 3-11 4-5 4-9 4-10 5-8 5-11 6-7 6-11 7-8 7-9 7-10 8-10 9-10")
E,T,L,R = (8,18),(1,11),(2,8),(1,6)
S = {0,1,3,4,7,11,12,13,15,17}

def cut(a,e):
 b=[s.copy() for s in a]
 for x,y in e:b[x].remove(y);b[y].remove(x)
 return b

from collections import defaultdict
from fractions import Fraction
def hist(g,removed,first,last,head=False):
    graph=cut(g,removed)
    ids=np.arange(1<<len(g),dtype=np.int32)
    def label(points):
        return sum(((ids>>j)&1)<<i for i,j in enumerate(points))
    edges=[(i,j) for i in range(len(g)) for j in graph[i] if i<j]
    size=sum(((ids>>i)^(ids>>j))&1 for i,j in edges)
    change=4-2*sum((ids^(ids>>i))&1 for i in graph[0]) if head else np.zeros_like(ids)
    # three independent fields in a compact integer encoding
    key=(((np.zeros_like(ids)+label(first))*4+label(last))*64+size)*9+(change+4)
    data=np.bincount(key);out=[]
    for idx in np.flatnonzero(data):
        x,j=divmod(int(idx),9);x,h=divmod(x,64)
        a,b=divmod(x,4)
        out.append((a,b,h,j-4,int(data[idx])))
    return out

def propagate(dp,table):
    nxt=defaultdict(int)
    for (r,h,z),w in dp.items():
        for a,b,c,_,v in table:
            nxt[b,h+c+(r^a).bit_count(),z]+=v*w
    return nxt

def original():
    mid=hist(G,[L,R],L,R)
    end=hist(C,[T],T,[])
    dp={(b,h,z):w for _,b,h,z,w in hist(H,[E],[],E,True)}
    for k in range(25):
        if k%6==0:
            n=32+12*k
            data=propagate(dp,end)
            assert sum(data.values())==1<<n
            assert all(h%2==0 and data[0,h+z,-z]==w for (_,h,z),w in data.items())
            pairs=defaultdict(int)
            for (_,h,z),w in data.items():
                for (_,j,t),v in data.items():
                    pairs[h+j,z+t]+=w*v
            total=defaultdict(int)
            for (h,z),w in pairs.items():total[h]+=w
            col=sum(w*w for w in total.values())
            joint=sum(w*w for w in pairs.values())
            norm=Fraction(col,1<<(4*n))
            b2=Fraction(col-joint,2*(1<<(4*n)))
            d=1<<(n-1)
            residual=norm-Fraction(2,d*(d+1))
            print('N, ||Pv||^2, b^2 / residual, b(w)^2 / norm(w)^2',
                  n,float(norm),float(b2/residual),float(Fraction(4,n)-Fraction(8,n*n)))
            assert 0<b2<residual
        if k<24:dp=propagate(dp,mid)
if __name__=='__main__':original()

# One compressed step on the readout. Fixed flip supports give classical local sums.
def response(g):
    from itertools import product
    n=len(g);m=2*n
    rows={}
    for name in 'CTK':
        single=defaultdict(Fraction);joint=defaultdict(Fraction)
        if name=='C':
            single[0]=m;joint[0,0]=m-8
        else:
            subsets=[(i,) for i in range(n)] if name=='K' else [(i,j) for i in range(n) for j in g[i] if i<j]
            for sub in subsets:
                boundary=[(i,j) for i in sub for j in g[i] if j not in sub]
                support=set(sub)|{j for i,j in boundary}
                count=1<<len(support)
                for val in product((-1,1),repeat=len(support)):
                    s=dict(zip(support,val))
                    def read():
                        h=sum(s[i]*s[j] for i,j in boundary)
                        return h,h if name=='K' else -s[sub[0]]*s[sub[1]]
                    h,u=read()
                    if 0 in s:s[0]*=-1
                    k,w=read()
                    single[h]+=Fraction(u*u,count)
                    joint[h,k]+=Fraction(u*w,count)
        assert sum(single.values())==m*(2 if name=='K' else 1)
        rows[name]=(single,joint)
    a=b=0
    for l,r,c in [('C','C',3),('C','T',1),('T','C',1),('T','T',3),('K','K',1)]:
        x,z=rows[l];y,w=rows[r]
        a+=c*c*sum(v*y.get(-h,0) for h,v in x.items())
        b+=c*c*sum(v*w.get((-h,-k),0) for (h,k),v in z.items())
    return Fraction(a,64*m*m),Fraction(a-b,2*a)
def chain(k):
    blocks=[cut(H,[E])]+[cut(G,[L,R]) for _ in range(k)]+[cut(C,[T])]
    g=[];prev=None
    for j,part in enumerate(blocks):
        n=len(g)
        g.extend([{n+x for x in row} for row in part])
        if prev:
            for a,b in zip(prev,L if j<=k else T):
                g[a].add(n+b);g[n+b].add(a)
        prev=[n+x for x in (E if j==0 else R)]
    return g
if __name__=='__main__':
    for k in (0,6,12,18,24):
        g=chain(k);a,b=response(g)
        den=466524*k*k+2489652*k+3321631
        assert a==Fraction(den,4096*(2*len(g))**2) and b==Fraction(187368*k+455846,den)
        print('readout',len(g),a,b,float(b),float(len(g)*b),flush=True)
