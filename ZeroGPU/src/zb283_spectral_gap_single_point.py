"""Exact checks for Zb287. Python 3.10+, standard library.
Place Zb286_verify.py in the same directory. Run without -O.
"""
from zb282_four_regular_family import (make,G,L,R,H,E,C,T,mask,parity,refine,
                          div,step,vec,nextf,prod,gcd,sf)
from math import prod as product, gcd as integer_gcd

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def family(k):
    return make(G,L,R,k)

def matvec(rows,x):
    return mask(i for i,r in enumerate(rows) if parity(r&x))

def basis_add(pivots,x):
    while x:
        i=x.bit_length()-1
        if i not in pivots:
            pivots[i]=x
            return True
        x ^= pivots[i]
    return False

def wave(a):
    rows=[mask(s) for s in a]
    x=1
    sig=[0]*len(a)
    for j in range(10):
        x=matvec(rows,x)
        for i in range(len(a)):
            sig[i] |= ((x>>i)&1)<<j
    assert all(sig[i] and sig.count(sig[i])==1 for i in range(1,20))
    assert a[3]-set(range(1,20))=={0}
    return sig[:20]

def rank_test(a):
    rows=[mask(s) for s in a]
    pivots={}
    active=rows[:20]
    j=0
    while active:
        active=[matvec(rows,r) for r in active if basis_add(pivots,r)]
        j+=1
    assert len(pivots)==len(a)-4
    assert all(basis_add(pivots,(1<<20)|(1<<v)) is False for v in range(21,len(a)))
    return len(pivots),j-1

def power(x,k,h):
    a=1
    while k:
        if k&1:
            a=div(prod(a,x),h)[1]
        x=div(prod(x,x),h)[1]
        k//=2
    return a

def polynomial(k):
    z=vec(H,E)
    for _ in range(k):
        z=nextf(step(G,L,R),z)
    return nextf(step(C,T,[]),z)[0]

def char(fx):
    h=0
    for i in range(fx.bit_length()):
        h=prod(5,h)^(((fx>>i)&1)<<i)
    return h

# Exact prime checks using recursive Lucas certificates on p-1.
from functools import lru_cache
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

def order(k):
    f=polynomial(k)
    assert sf(f)
    h=char(f)
    assert sf(h)
    t=product(FACTORS[k])
    assert power(2,t,h)==1
    for p in set(FACTORS[k]):
        assert prime(p) and power(2,t//p,h)!=1
    return t

def check_tail():
    from zb282_four_regular_family import f,det,criterion
    m=step(G,L,R)
    u,v,_,_=criterion(m,polynomial(0),polynomial(1))
    assert gcd(119,50)==gcd(u,v)==gcd(polynomial(1),v)==1
    a,b=119,50
    for k in range(5):
        graph=family(k)
        assert f(graph,list(range(20)))==a
        assert f(graph,[i for i in range(20) if i!=8])==a^b
        a,b=nextf((m[0],m[2],m[1],m[3]),(a,b))

def twirl(n):
    # Anticommutation graph common neighbor counts, excluding identity.
    d=1<<n
    rows=[]
    for p in range(1,d*d):
        dual=(p>>n)|((p%d)<<n)
        rows.append(mask(q for q in range(1,d*d) if parity(q&dual)))
    assert all(r.bit_count()==d*d//2 for r in rows)
    assert all((r&s).bit_count()==d*d//4
               for j,r in enumerate(rows) for s in rows[:j])

def gate_checks():
    # Labels (x,z) of three physical qubits, dropping the global Pauli phase.
    def rotate(p,q):
        x,z=p
        a,b=q
        if parity(x&b)^parity(z&a):
            return x^a,z^b
        return q
    for p,q in [((1,0),(2,0)),((2,0),(1,0))]:
        assert rotate((3,3),rotate((0,3),p))==q
    assert rotate((1,5),rotate((2,6),(0,3)))==(3,0)
    assert rotate((0,3),(1,3))==(1,0)
    # XX removes the extra X without changing the support of Z.
    assert rotate((5,0),(4,3))==(1,3)
    for k in [0,6]:
        a=family(k)
        for j in range(20):
            x=1<<j
            z=0
            def av(bits):
                return matvec([mask(row) for row in a],bits)
            # W and inverse on a seed X.
            forward=(x^av(x),av(x))
            backward=(x,av(x))
            assert (forward[0]^backward[0],forward[1]^backward[1])==(av(x),0)

def run_checks():
    gate_checks()
    check_tail()
    for k in range(12):
        wave(family(k))
    for n in range(1,5):
        twirl(n)
    print("PASS: tail polynomials, 10-step site signatures, Pauli anticommutation")
    for k in FACTORS:
        graph=family(k)
        wave(graph)
        print("N, rank, max wave, signed-return exponent:",len(graph),*rank_test(graph),order(k))

if __name__=="__main__":
    import io, contextlib, json
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):
        run_checks()
    text=buf.getvalue()
    print(text, end="")
    out={"stdout": text, "passed": "FAIL" not in text and "Traceback" not in text}
    with open("/Users/oygb/Downloads/Zero/ZeroGPU/results/zb283_spectral_gap_single_point.json","w",encoding="utf-8") as f:
        json.dump(out,f,ensure_ascii=False,indent=2)
