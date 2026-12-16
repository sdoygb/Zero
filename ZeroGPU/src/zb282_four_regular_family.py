"""Zb286. Exact certificate. Python 3.10+ standard library only.
Run python3 Zb286_verify.py, with assertions enabled.
Polynomials over GF(2) use bit i for the coefficient of t**i.
"""
from functools import lru_cache
from math import gcd as int_gcd, lcm
if not __debug__:
    raise RuntimeError("Run without -O")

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

def step(a,e,t):
 # input closed (x,y), open (x+zy,x,x,y); output closed and deletion
 L,R=e;z=cut(a,[e])
 def row(drop):
  r=f(z,drop)
  return r^(f(z,[L]+drop)^f(z,[R]+drop))<<1,(r<<1)^(f(z,[L,R]+drop)<<2)
 return *row([]),*row(list(t))

def vec(a,e):return f(a),f(a,e)

def det(M):a,b,c,d=M;return prod(a,d)^prod(b,c)

def nextf(M,z):
 a,b,c,d=M;x,y=z
 return prod(a,x)^prod(b,y),prod(c,x)^prod(d,y)

def criterion(M,x,y):
 u=M[0]^M[3];v=det(M)
 w=prod(u,y)^prod(v,x)
 J=prod(x,diff(w))^prod(diff(x),w)
 return u,v,w,J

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

def check_polynomials():
    m=step(G,L,R)
    z=vec(H,E)
    cap=step(C,T,[])[:2]
    assert (z,m,cap)==((361,59),(79,34,33,118),(119,50))
    values=[]
    for k in range(6):
        x=prod(z[0],cap[0])^prod(z[1],cap[1])
        values.append(x)
        if k<3:
            assert f(make(G,L,R,k))==x
        z=nextf(m,z)
    x,y=values[:2]
    u,v,w,J=criterion(m,x,y)
    assert (x,y,u,v,w,J)==(25417,1853857,57,6928,121543945,69811307520)
    assert gcd(u,v)==gcd(y,v)==1
    assert sf(x) and sf(values[4])
    product=1
    for h,exponent,period,bad in [(2,10,1,[]),(3,2,2,[]),(47,2,2046,list(range(26,2046,66))),
                                  (193,2,10922,[])]:
        for j in range(2,1<<((h.bit_length()-1)//2+1)):
            assert div(h,j)[1]
        for _ in range(exponent):
            product=prod(product,h)
        square=prod(h,h)
        a,b=div(x,square)[1],div(y,square)[1]
        initial=a,b
        zeros=[]
        for i in range(period):
            if not a:
                zeros.append(i)
            a,b=b,div(prod(u,b)^prod(v,a),square)[1]
        assert (a,b)==initial and zeros==bad
        assert all(i%int_gcd(period,6) for i in zeros)
        print("factor, period, bad count:",h,period,len(zeros))
    assert product==J
    print("PASS: matching transfer, derivative obstruction, all residue cycles")

def mask(s):
    return sum(1<<i for i in s)

def check_kernel(a):
    K=[mask(s) for s in [{1,4,5,9,11,12,13,14,16},S,
       {0,1,2,4,5,6,7,8,9,12,14,15,18}|set(range(20,len(a))),
       {0,5,7,9,10,11,13,14,15,19}]]
    assert len(kernel(a))==4
    assert len({k for k in combinations_xor(K)})==16
    for x in K:
        assert all(parity(mask(row)&x)==0 for row in a)
        q=sum(1 for i,j in edges(a) if (x>>i)&(x>>j)&1)%2
        assert q==parity(x&mask(S))

def combinations_xor(K):
    out=[0]
    for x in K:
        out += [y^x for y in out]
    return out

def check_local():
    for k in range(7):
        a=make(G,L,R,k)
        check_kernel(a)
        explicit_site(a)
        assert all(len(row)==4 for row in a)
        assert all(a[i]&S==H[i]&S for i in S)
        for is_head in [True,False]:
            P=([S-{11,12},{11,12},set(range(len(a)))-S] if is_head else
               [{i} for i in range(20)]+[set(range(20,len(a)))])
            goal=range(20) if is_head else range(20,32)
            rounds=next(i for i,Q in enumerate(refine(a,P),1) if all({v} in Q for v in goal))
            assert rounds==4
    print("PASS: kernel witnesses and finite propagation windows")

# Independent Clifford action on i**phase X**x Z**z, preserving all signs.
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

def explicit_site(a):
    def odd(p,q):
        assert p.isdisjoint(q)
        return {v for v in p if len(a[v]&q)%2}
    outside=set(range(len(a)))-S
    I={11,12}
    D=odd(outside,I)
    F=odd(S-I,D)
    J=odd(D,outside-D)
    P=odd(F,(S-I)-F)
    assert (D,F,J,P,odd(P,J))==({2,5,6,9,14,16,18,19},{0,1,3,7},{2,5,18,19},{0,7},{0})

def main():
    check_polynomials()
    check_local()
    a=make(G,L,R,0)
    t=lcm(4**6-1,4**8-1)
    signed_check(a,t,S)
    sub=[{sorted(S).index(j) for j in a[i]&S} for i in sorted(S)]
    signed_check(sub,63,{sorted(S).index(i) for i in S-{11,12}})
    print("PASS: direct signed Clifford checks, N=32, power",t,"and induced block S")
    for k, power in [(6,18518801667747479295),
                     (12,374144419156711147060143317175368453031918731001855)]:
        signed_check(make(G,L,R,k),power,S)
        print("PASS: direct signed Clifford check, N =",32+12*k)
    for k in [0,6,12,18,24]:
        a=make(G,L,R,k)
        check_kernel(a)
        explicit_site(a)
        P=[S-{11,12},{11,12},set(range(len(a)))-S]
        for i,Q in enumerate(refine(a,P),1):
            if len(Q)==len(a):
                break
        assert len(Q)==len(a)
        print("PASS: N =",len(a),"all singleton blocks in",i,"rounds")
def main_with_json():
    import io, contextlib, json
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):
        main()
    text=buf.getvalue()
    print(text, end="")
    out={"stdout": text, "passed": "FAIL" not in text and "Traceback" not in text}
    with open("/Users/oygb/Downloads/Zero/ZeroGPU/results/zb282_four_regular_family.json","w",encoding="utf-8") as f:
        json.dump(out,f,ensure_ascii=False,indent=2)

if __name__=="__main__":
    main_with_json()
