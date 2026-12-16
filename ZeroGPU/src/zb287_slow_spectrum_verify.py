"""Standalone Python 3.10+, NumPy. Use OPENBLAS_NUM_THREADS=1."""
import numpy as np
if not __debug__:raise RuntimeError("Use assertions")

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

def power(A,n):
    return np.linalg.matrix_power(A,n)

def tail(T,L,k,x,y,v,w):
    # x weights the suffix b; y the prefix a.
    I=np.eye(len(T));X=x*T;Y=y*T
    right=np.linalg.solve(I-Y,v)
    left=np.linalg.solve((I-X).T,w)
    Z=power(np.block([[X,L],[0*T,Y]]),k)
    D=Z[:len(T),len(T):]
    return (1-x)*(1-y)*(left@Z[:len(T),:len(T)]@L@right+w@D@Y@right)

def check(n,edges,J=3):
    B,C=cyclic(n,edges)
    d=len(C);m=len(edges)
    P,Pd=transfer(C);Q,Qd=transfer(B)
    T=Q@P
    v=np.eye(1,d**4)[0]
    w=np.kron(C/m,C/m).ravel()
    rates=1-2.**(-np.arange(J+1))
    M=320
    weights=np.mean([(1-r)*r**np.arange(M) for r in rates],axis=0)
    pre=[v];post=[w]
    for i in range(1,M):
        pre.append(T@pre[-1]);post.append(post[-1]@T)
    pre,post=np.array(pre),np.array(post)
    rows=np.add.outer(np.arange(M),np.arange(M))
    grid=np.outer(weights,weights)
    peaks=[];diffs=[]
    for label,L in [('gamma',Q@Pd),('beta',Qd@P)]:
        values=post@L@pre.T
        assert values.min()>-1e-9
        vals=[]
        for k in (0,1,3,8,17):
            direct=(grid*values)[rows>=k].sum()
            compact=sum(tail(T,L,k,x,y,v,w) for x in rates for y in rates)/len(rates)**2
            err=abs(direct-compact)
            assert err<2e-9,(k,direct,compact)
            diffs.append(err)
            vals.append(compact)
        peaks.append(vals)
    print("N, cyclic dim, max error:",n,d,max(diffs))
    print("averaged tails (0,1,3,8,17):",np.mean(peaks,axis=0))

def synthetic():
    # Deliberate signed cancellation, one exact fixed direction, and zero mode.
    t=np.diag([1.,.999999,.999998,.42,0.])
    v=w=np.ones(5)
    c=np.array([0.,1.,-1.,0.,0.])
    l=np.outer(c,c)
    for x,y in [(0.,.875),(.5,.5),(.92,.73)]:
        for k in (0,2,11,64):
            a=np.arange(1024)
            f=t[1,1]**a-t[2,2]**a
            s=np.outer((1-x)*x**a*f,(1-y)*y**a*f)
            z=s[np.add.outer(a,a)>=k].sum()
            assert abs(tail(t,l,k,x,y,v,w)-z)<1e-15
    print("synthetic cancellation checks PASS")
if __name__=='__main__':
    synthetic()
    check(3,[(0,1),(1,2)])
    check(5,[(i,j) for i in range(5) for j in range(i)])
    check(4,[(0,1),(1,2),(2,3),(3,0)])

# Exact GF(2) edge-return checks.
from functools import lru_cache
from math import gcd as integer_gcd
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

def two(a,e,b,t):
 n=len(a);d=cut(a,[e])+[{j+n for j in s} for s in cut(b,[t])]
 for x,y in zip(e,t):d[x].add(y+n);d[y+n].add(x)
 return d

def make(G,L,R,k):
 a=H;e=E
 for i in range(k):
  e2=tuple(len(a)+x for x in R)
  a=two(a,e,G,L);e=e2
 return two(a,e,C,T)

def edges(a):
 return [(u,v) for u,s in enumerate(a) for v in s if u<v]


def family(k):return make(G,L,R,k)
def mask(s):return sum(1<<i for i in s)
@lru_cache(None)
def prime(p):
    if p==2:
        return True
    assert p>2 and p%2
    n=p-1
    divisors=[]
    d=2
    while d*d<=n:
        if n%d==0:
            divisors.append(d)
            while n%d==0:
                n//=d
        d+=1
    if n>1:
        divisors.append(n)
    assert all(prime(d) for d in divisors)
    for d in divisors:
        assert any(pow(b,p-1,p)==1 and integer_gcd(pow(b,(p-1)//d,p)-1,p)==1
                   for b in range(2,min(500,p)))
    return True

FACTORS={
    0:[3,7,257],
    6:[5,17,29,113,257,15790321],
    12:[3,3,5,7,7,13,29,43,113,127,337,1429,5419,14449],
    18:[3,7,11,31,73,151,251,257,601,631,1801,4051,23311],
    24:[3,3,3,3,3,19,23,89,127,163,135433,87211,272010961,581283643249112959],
}

from math import prod
def mul(a,b):
    v=0
    while b:
        low=b&-b
        v^=a<<(low.bit_length()-1)
        b^=low
    return v
def rem(a,b):
    while a.bit_length()>=b.bit_length():a^=b<<(a.bit_length()-b.bit_length())
    return a
def power_y(t,h):
    # y^2=x y+1
    a,b=1,0
    for j in bin(t)[2:]:
        c=mul(b,b)
        a,b=rem(mul(a,a)^c,h),rem(c<<1,h)
        if j=='1':a,b=b,rem(a^(b<<1),h)
    return a,b
def apply(rows,x):
    v=0
    while x:
        low=x&-x;v^=rows[low.bit_length()-1];x^=low
    return v
def ann(rows,x):
    d={};p=1
    while x:
        y=x;w=p
        while y and y.bit_length() in d:
            z,u=d[y.bit_length()];y^=z;w^=u
        if not y:return w
        d[y.bit_length()]=(y,w)
        x=apply(rows,x);p<<=1
    raise ValueError
def test(k):
    g=family(k);rows=[mask(a) for a in g]
    pol={ann(rows,rows[i]^rows[j]) for i,j in edges(g)}
    t=prod(FACTORS[k])
    assert all(prime(p) for p in FACTORS[k])
    periods=[]
    for h in pol:
        a=t
        assert power_y(a,h)==(1,0)
        for p in FACTORS[k]:
            if power_y(a//p,h)==(1,0):a//=p
        periods.append(a)
    assert min(periods)==t and min(h.bit_length()-1 for h in pol)>=k//2
    print(len(g),min(x.bit_length()-1 for x in pol),len(pol),min(periods),t,flush=True)
if __name__=='__main__':
    for k in FACTORS:test(k)
