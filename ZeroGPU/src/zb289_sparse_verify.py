"""Zb288: exact GF(2) certificate. Python 3.10+, standard library.
Place alongside zb282_family_verify.py and zb283_verify.py. Do not use python -O.
"""
from zb283_verify import family,matvec,mask,order,FACTORS
from math import isqrt

def columns(a):
    return [mask(v) for v in a]

def verify_windows():
    for k in range(8):
        a=family(k)
        b=columns(a)
        # Equal-energy witness annihilated by both extreme-frequency transitions.
        assert a[0]=={3,10,17,19} and a[1]=={4,5,10,17}
        def energy(neg):
            return sum(1 if (i in neg)==(j in neg) else -1
                       for i,row in enumerate(a) for j in row if i<j)
        assert energy({10,17})==energy({10,17,0,1})
        counts=[sum((v&w).bit_count()%2 for w in b) for v in b]
        assert max(counts)==12 and counts.count(12)==1 and counts[12]==12
        z=matvec(b,b[12])
        assert z==mask([0,1,2,5,7,8,9,10,14,15,19,28 if k else 31])
        assert z^b[12]^(1<<12)==mask([0,1,2,7,8,9,10,12,14,15,16,18,28 if k else 31])
    a=family(6)
    for j in (0,1,2):
        n=20+12*j
        rows=[w&((1<<n)-1) for w in columns(a)[:n]]
        outputs=[1<<i for i in ([8,18] if j==0 else [n-11,n-6])]
        signatures=[0]*n
        for t in range(4 if j==0 else 3):
            for v in range(n):
                signatures[v] |= sum((x>>v&1)<<(2*t+h) for h,x in enumerate(outputs))
            outputs=[matvec(rows,x) for x in outputs]
        if j==0:
            assert signatures.count(signatures[0])==1 and signatures[0]==64
            print("Head signatures",signatures)
        else:
            assert all(signatures[-12:])
            assert signatures[-12:]==[16,17,4,16,4,8,34,8,24,36,16,32]
            print("Block",j,"signatures",signatures[-12:])
    assert [[int(j in a[i]) for j in (21,26)] for i in (22,28)]==[[1,0],[0,1]]
    print("PASS: unique bandwidth, propagation windows")

def apply(cols,x):
    y=0
    while x:
        bit=x&-x
        y^=cols[bit.bit_length()-1]
        x^=bit
    return y

def clifford_columns(a):
    n=len(a)
    return [((v<<n)^v^(1<<j)) for j,v in enumerate(columns(a))]+[(1<<j)|(1<<(n+j)) for j in range(n)]

def matrix_powers(a,t):
    u=clifford_columns(a)
    powers=[]
    for _ in range(t.bit_length()):
        powers.append(u)
        u=[apply(u,col) for col in u]
    return powers

def periods(k):
    a=family(k)
    n=len(a)
    t=order(k)
    powers=matrix_powers(a,t)
    def returns(x,r):
        y=x
        while r:
            bit=r&-r
            y=apply(powers[bit.bit_length()-1],y)
            r^=bit
        return y^x in (0,(1<<n)-1)
    vals=[]
    primes=sorted(set(FACTORS[k]))
    for i in range(1,n):
        x=1^(1<<i)
        assert returns(x,t)
        r=t
        for q in primes:
            assert not returns(x,r//q)
        vals.append(r)
    assert min(vals)==max(vals)==t
    p=min(vals)
    # Every single orbit of length <= m has period <= m.
    # Two different orbits with total size <= m have lcm <= m*m/4.
    m=min(p-1,isqrt(4*p-1))
    assert max(m,m*m//4)<p
    print("N, min pair period, certified m:",n,p,m,flush=True)
    return vals

if __name__=='__main__':
    verify_windows()
    for k in FACTORS:
        periods(k)
