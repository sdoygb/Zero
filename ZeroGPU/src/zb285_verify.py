"""Python 3.10+, standard library. Standalone. Run without -O."""
from functools import lru_cache
from math import lcm
if not __debug__: raise RuntimeError("Enable assertions")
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
S = {0,1,3,4,7,11,12,13,15,17}
def edges(a):
 return [(u,v) for u,s in enumerate(a) for v in s if u<v]

def prod(a,b):return 0 if not b else a*(b%2)^prod(2*a,b//2)

def div(a,b):
 q=0
 while a.bit_length()>=b.bit_length():
  t=1<<(a.bit_length()-b.bit_length());q^=t;a^=t*b
 return q,a

def gcd(a,b):return a if not b else gcd(b,div(a,b)[1])

def diff(x):return sum(1<<(i-1) for i in range(1,x.bit_length(),2) if x>>i&1)

def sf(p):return gcd(p,sum(1<<(i-1) for i in range(1,p.bit_length(),2) if p>>i&1))==1

def f(a,drop=()):
 adj=[sum(1<<j for j in s) for s in a]
 @lru_cache(None)
 def rec(x):
  if not x:return 1
  b=x&-x;u=x^b;t=adj[b.bit_length()-1]&u
  z=rec(u)
  while t:
   b=t&-t;t^=b
   z^=rec(u^b)<<1
  return z
 return rec((1<<len(a))-1-sum(1<<(v%len(a)) for v in drop))

def refine(a,P):
    while True:
        Q=[]
        for S in P:
            h={}
            for v in sorted(S):
                sig=tuple(len(a[v]&T)%2 for T in P if S!=T)
                h.setdefault(sig,set()).add(v)
            Q.extend(h.values())
        yield Q
        if len(Q)==len(P):return
        P=Q

def kernel(a):
 d={};K=[]
 for i,S in enumerate(a):
  y=sum(1<<v for v in S);x=1<<i
  while y:
   p=y.bit_length()-1
   if p not in d:d[p]=(x,y);break
   u,w=d[p];x^=u;y^=w
  if y==0:K.append(x)
 return K

def parity(x):return x.bit_count()%2

def mask(s):
    return sum(1<<i for i in s)
def signed_check(a,t,negative):
    n=len(a)
    basis=[(0,1<<j,0) for j in range(n)]+[(0,0,1<<j) for j in range(n)]
    edge_masks=[(1<<i)|(1<<j) for i,j in edges(a)]
    def layer(word):
        phase,x,z=word
        for e in edge_masks:
            if parity(e&x):
                phase+=1
                z^=e
        phase-=z.bit_count()
        return phase%4,x^z,z
    def apply(tab,word):
        phase,x,z=word
        bits=x|(z<<n)
        x=z=0
        while bits:
            b=bits&-bits
            r,u,v=tab[b.bit_length()-1]
            phase+=r+2*parity(z&u)
            x^=u
            z^=v
            bits^=b
        return phase%4,x,z
    tab=list(map(layer,basis))
    images=basis[:n]
    while t:
        if t&1:
            images=[apply(tab,w) for w in images]
        t>>=1
        if t:
            tab=[apply(tab,w) for w in tab]
    assert images==[(2*int(i in negative),1<<i,0) for i in range(n)]

def ring(n,reverse=True):
    g=[{20*j+v for v in H[i] if {i,v}!={2,16}}
       for j in range(n) for i in range(20)]
    cross=[]
    for j in range(n):
        k=(j+1)%n
        x=20*j+(16 if j==0 and reverse else 2)
        y=20*k+(2 if k==0 and reverse else 16)
        assert y not in g[x]
        g[x].add(y);g[y].add(x)
        cross.append((x,y))
    assert all(len(row)==4 for row in g)
    return g,cross

def mv(g,v):
    return mask(i for i,s in enumerate(g) if parity(mask(s)&v))

def char(g):
    q=f(g)
    return mask(len(g)-2*j for j in range(q.bit_length()) if q>>j&1)

def check_H():
    assert char(H)==1066256
    assert gcd(301,48548)==1
    for h in [301,59]:
        for i in range(2,1<<((h.bit_length()-1)//2+1)):assert div(h,i)[1]
    assert diff(48548)==prod(59,59)<<4
    assert div(1066256^48548,59)[1]==27
    # formal inverse: (xI-H0)^(-1)_{2,16} = sum walks[j] x^(-1-j)
    g=[set(s) for s in H];g[2].remove(16);g[16].remove(2)
    p=0;v=1<<2;c=char(g)
    for j in range(20):
        if v>>16&1:p^=c>>(1+j)
        v=mv(g,v)
    assert p==48548
    K=kernel(H)
    assert len(K)==4
    assert {(v>>2&1,v>>16&1) for v in K}|{(0,0)} >= {(1,0),(0,1)}
    assert mv(H,mask(S))==0
    for v in K:
        assert parity(v&mask(S))==sum((v>>i&1)*(v>>j&1) for i,j in edges(H))%2
    for j in range(20):
        y=0
        for i in range(9,-1,-1):
            y=mv(H,y)^(((602>>i)&1)<<j)
        assert y==0
    sub=[{sorted(S).index(j) for j in H[i]&S} for i in sorted(S)]
    signed_check(sub,63,{sorted(S).index(i) for i in S-{11,12}})
    print('H: characteristic polynomial, cofactor, derivative, kernel, signs PASS')

def window(n):
    g,links=ring(n)
    u={20*i+j for i in range(n) for j in S}
    I={20*i+j for i in range(n) for j in (11,12)}
    P=[u-I,I,set(range(len(g)))-u]
    seq=[]
    for _,P in zip(range(6),refine(g,P)):seq.append(len(P))
    assert seq==[4,6,14,27,52,80]
    assert all({j} in P for j in range(20))
    assert all(len({v%20 for v in group})==1 for group in P)
    assert len(kernel(g))==2*n+2
    # Verify simultaneous port permutation by the actual edge sets
    ids=list(range(20*n))
    for a,b in links:ids[a],ids[b]=ids[b],ids[a]
    for a,b in [(2,3),(3,7),(7,16),(3,7),(2,3)]:
        for j in range(n):
            x,y=20*j+a,20*j+b
            assert y in g[x]
            ids[x],ids[y]=ids[y],ids[x]
    assert all(ids[20*((j+1)%n)+(16 if j==n-1 else 2)]==20*j+(16 if j==0 else 2) for j in range(n))
    print('n',n,'kernel',2*n+2,'colors',seq,'shift PASS')
def powmod(a,t,h):
    v=1
    while t:
        if t&1:v=div(prod(v,a),h)[1]
        a=div(prod(a,a),h)[1];t>>=1
    return v
def exact_small(n):
    # Construct a minimal annihilator directly, without using the cofactor formula
    g,_=ring(n)
    rows=[mask(s) for s in g]
    def mulv(v):
        y=0
        while v:
            b=v&-v;y^=rows[b.bit_length()-1];v^=b
        return y
    h=1
    for i in range(len(g)):
        piv={};v=1<<i;w=1
        while v:
            j=v.bit_length()
            if j in piv:
                a,b=piv[j];v^=a;w^=b
            else:
                piv[j]=v,w;v=mulv(v);w<<=1
        h=prod(h,div(w,gcd(h,w))[0])
    assert sf(h)
    # y^d h1(y+y^-1) with h1=h/x
    h>>=1;d=h.bit_length()-1
    z=0
    for i in range(d+1):
        z=prod(z,5)^(((h>>(d-i))&1)<<i)
    # Obtain actual order from GF(2) factor degrees
    a=2;b=z;period=1
    for j in range(1,2*d+1):
        a=div(prod(a,a),z)[1]
        m=gcd(b,a^2)
        if m!=1:
            b=div(b,m)[0];period=lcm(period,2**j-1)
        if b==1:break
    assert b==1 and powmod(2,period,z)==1
    r=n.bit_length()
    bound=lcm(2**16-1,*(2**(2*r*i)-1 for i in range(1,19)))
    assert powmod(2,bound,z)==1
    signed_check(g,period,{20*i+j for i in range(n) for j in S})
    print('N',20*n,'degree minimal polynomial',d+1,'signed check exponent',period,'PASS')
if __name__=='__main__':
    check_H()
    for n in [15,27,31,63]:window(n)
    for n in [7,15]:exact_small(n)
