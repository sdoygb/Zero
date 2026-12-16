"""GF(2) checks of the controlled Pauli construction. Python 3.10+.
Standalone."""
if not __debug__:raise RuntimeError("Enable asserts")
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


def parity(x):return x.bit_count()%2
def mask(s):return sum(1<<i for i in s)
def family(k):return make(G,L,R,k)
def columns(a):return [mask(row) for row in a]
def clifford_columns(a):
    n=len(a)
    return [((v<<n)^v^(1<<j)) for j,v in enumerate(columns(a))]+[(1<<j)|(1<<(n+j)) for j in range(n)]
def apply(cols,x):
    y=0
    while x:
        bit=x&-x
        y^=cols[bit.bit_length()-1]
        x^=bit
    return y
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

from random import Random
def check(k):
    a=family(k);n=len(a);M=clifford_columns(a)
    s=mask(S);ones=(1<<n)-1
    assert apply(M,s)==s
    assert len(kernel(a))==4
    def pair(p,q):return parity((p>>n)&q)^parity((q>>n)&p)
    def rotate(p,q):return p^(q if pair(p,q) else 0)
    # echelon system with coefficient records
    piv={}
    def reduce(x,y=0):
        while x:
            i=x.bit_length()-1
            if i not in piv:break
            u,w=piv[i];x^=u;y^=w
        return x,y
    waves=[1<<h for h in range(20)]
    codes=[]
    for t in range(2*n):
        for h,x in enumerate(waves):
            assert not pair(s,x)
            u,w=reduce(x,1<<len(codes))
            if u:
                piv[u.bit_length()-1]=u,w
                codes.append((t,h,x))
        waves=[apply(M,x) for x in waves]
        if len(piv)==2*n-4:break
    assert len(piv)==2*n-4
    for i in range(n):assert not reduce(1<<i)[0]
    for i in range(20,n):assert not reduce(((1<<i)^(1<<20))<<n)[0]
    # Representatives for head-supported even z modulo image(A)
    def canonical(x):
        for i in sorted(piv,reverse=True):
            if x>>i&1:x^=piv[i][0]
        return x
    seeds={}
    for i in range(20):
        for j in range(i):
            z=((1<<i)^(1<<j))<<n
            if pair(z,s):seeds[canonical(z)]=z
    assert len(seeds)==4
    rng=Random(137+k)
    def anti(p):
        assert pair(p,s)
        y=seeds[canonical(p)]
        residual,coeff=reduce(p^y)
        assert not residual
        for i,(_,_,q) in enumerate(codes):
            if coeff>>i&1:
                y=rotate(rotate(y,q),q^s)
        if p!=y:y=rotate(y,s)
        assert p==y
    for _ in range(128):
        x,z=rng.getrandbits(n),rng.getrandbits(n)
        z^=parity(z)
        p=x^(z<<n)
        if pair(p,s):anti(p)
        elif p not in (0,ones):
            for _ in range(200):
                v=rng.getrandbits(2*n)
                v^=parity(v>>n)<<n
                if pair(v,s) and pair(v,p):break
            assert pair(v,s) and pair(v,p)
            anti(v);anti(p^v);assert rotate(v,p^v)==p
    print('N, wave rank, last time, seed classes, targets:',n,len(piv),t,len(seeds),128)
if __name__=='__main__':
    for k in [0,6,12,18,24]:check(k)

def ring_sweep(n):
    outgoing=[20*i+(2 if i else 16) for i in range(n)]
    incoming=[20*i+(16 if i else 2) for i in range(n)]
    cross=[(outgoing[i],incoming[(i+1)%n]) for i in range(n)]
    # Each XX, YY, ZZ quarter rotation acts by the stated transvection.
    # Check both X and Z, including that the product gives a true SWAP on labels.
    def pair4(p,q):return parity(((p>>2)&q)^((q>>2)&p))
    def conj(v,gens):
        for q in gens:
            if pair4(v,q):v^=q
        return v
    assert [conj(1<<i,[3,15,12]) for i in range(4)]==[2,1,8,4]
    assert [conj(1<<i,[15,12]) for i in range(2)]==[2,1]
    def switch(v,links):
        for x,y in links:v[x],v[y]=v[y],v[x]
    a,b=0,1
    allids=list(range(20*n))
    observed=set(range(20))
    for lane in range(20):
        ids=allids.copy()
        stage=[(20*j+lane,outgoing[j]) for j in range(1,n)]
        switch(ids,stage)
        for t in range(n):
            assert ids[a]==a and ids[b]==b
            if t:
                assert ids[outgoing[0]]==20*(n-t)+lane
                observed.add(ids[outgoing[0]])
            switch(ids,cross)
            switch(ids,zip(outgoing,incoming))
        switch(ids,stage)
        assert ids==allids
    assert observed==set(allids)
    print("ring sweep, all X and Z positions covered:",len(observed))
if __name__=='__main__':
    for n in (15,63):ring_sweep(n)
