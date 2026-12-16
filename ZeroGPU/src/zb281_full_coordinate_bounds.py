"""Exact finite checks for Zb281 and the conditional Zb282 propagation. Python 3.10+, standard library.
Run python3 Zero_QAOA_verify.py. No floating point sampling or input files.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import comb
from itertools import combinations

def cycle(n):
    return [(i,(i+1)%n) for i in range(n)]

def fourier(n, edges, p):
    # Exp(-i k.theta), angles gamma1,beta1,... . Initial common
    # normalization 2^(-n/2) is deferred. Each X gate adds denominator 2.
    cost = [sum(1-2*(((z>>i)^(z>>j))&1) for i,j in edges) for z in range(1<<n)]
    a = [{():1} for _ in cost]
    for _ in range(p):
        a = [{k+(c,0):v for k,v in row.items()} for row,c in zip(a,cost)]
        for i in range(n):
            nxt = []
            for z,row in enumerate(a):
                r = defaultdict(int)
                for source,sgn in [(row,1),(a[z^(1<<i)],-1)]:
                    for k,v in source.items():
                        r[k[:-1]+(k[-1]+1,)] += v
                        r[k[:-1]+(k[-1]-1,)] += sgn*v
                nxt.append({k:v for k,v in r.items() if v})
            a = nxt
    f = defaultdict(int)
    for c,row in zip(cost,a):
        if not c: continue
        for k,u in row.items():
            for l,v in row.items():
                f[tuple(i-j for i,j in zip(k,l))] += c*u*v
    return {k:F(v,1<<(n*(2*p+1))) for k,v in f.items() if v}

def verify(name,n,edges,p):
    f = fourier(n,edges,p)
    deg = [sum(i in e for e in edges) for i in range(n)]
    d,m = max(deg),len(edges)
    b = F(d*d*comb(2*d,d),(2*d-1)*2**(2*d+3))
    # For irregular graphs use the uniform sup bound proved in Zb281.
    q1 = 8*b*n*n if min(deg)==d else F(m*m,4*d*(2*d+1))
    results = []

    for i in range(2*p):
        j = i//2+1
        a = sum(v*v for k,v in f.items() if k[i])
        h = sum(k[i]**2*v*v for k,v in f.items())
        r = d+1 if min(deg)==d else 2*d
        lower = q1/(8*(2*r)**(j-1)*3**(p-j))
        assert h>=a>=lower>0,(name,i,a,h,lower)
        results.append((a,h))
    if name=="C4" and p==2:
        h = defaultdict(F)
        for k,u in f.items():
            if k[2]:
                for l,v in f.items():
                    if all(k[i]+l[i]==0 for i in (0,2,3)):
                        h[k[1]+l[1]] += u*v
        assert {k:v for k,v in h.items() if v}=={0:F(25,16),4:-F(1,8),-4:-F(1,8),8:-F(5,32),-8:-F(5,32)}
    if name=="K5" and p==2:
        h16=sum(v*f.get((-a,16-b,-c,-d),0) for (a,b,c,d),v in f.items() if c)
        assert h16==F(602475,4194304)
        print("K5 beta1 frequency 16:",h16)
    print(name,p,"(A,H) in layer order:", " ".join(f"({a},{h})" for a,h in results))
    return 2*p

def graph(n):
    E={(0,3),(0,4),(1,2),(1,3),(1,6),(2,3),(2,4),(2,6),(3,5),(4,5),(4,7),(5,6),(5,7)}
    E|={(i,i+d) for i in range(8,n) for d in (1,2) if i+d<n}
    E|={(6,8),(7,8),(7,9),(0,n-1),(0,n-2),(1,n-1)}
    return [{v for v in range(n) if tuple(sorted((u,v))) in E} for u in range(n)]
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
def check_family():
    for n in range(32,129):
        a=graph(n)
        assert all(len(s)==4 for s in a)
        tri=[sum(y in a[x] for x,y in combinations(g,2)) for g in a]
        sig=[(tri[i],sorted(tri[v] for v in a[i])) for i in range(n)]
        assert sig.count(sig[0])==1
        # Conditional on the singleton being generated. Check just four rounds.
        it=refine(a,[{0},set(range(1,n))])
        for _ in range(4): P=next(it)
        assert all({i} in P for i in range(8))
        for i in range(8,n): assert {v for v in a[i-2] if v>=i}=={i}
    print("PASS: 97 conditional graph propagation checks, N=32..128")

def main():
    check_family()
    cases=[("edge",2,[(0,1)]),("C3",3,cycle(3)),("C4",4,cycle(4)),
           ("C5",5,cycle(5)),("K4",4,list(combinations(range(4),2))),
           ("K5",5,list(combinations(range(5),2))),("P4",4,cycle(4)[:-1]),("star",4,[(0,i) for i in (1,2,3)]),
           ("paw",4,cycle(3)+[(0,3)]),("prism",6,cycle(3)+[(i+3,j+3) for i,j in cycle(3)]+[(i,i+3) for i in range(3)]),
           ("K33",6,[(i,j) for i in range(3) for j in range(3,6)])]
    count=sum(verify(*case,p) for case in cases for p in (1,2))
    count+=verify("C3",3,cycle(3),3)
    print("PASS:",count,"coordinate checks and C4/K5 Fourier identities")

if __name__=="__main__":
    import io, contextlib, json
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):
        main()
    text=buf.getvalue()
    print(text, end="")
    out={"stdout": text, "passed": "FAIL" not in text and "Traceback" not in text}
    Path=None
    with open("/Users/oygb/Downloads/Zero/ZeroGPU/results/zb281_full_coordinate_bounds.json","w",encoding="utf-8") as f:
        json.dump(out,f,ensure_ascii=False,indent=2)
