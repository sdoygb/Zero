"""Python 3.10+, NumPy. Standalone.
Small Lie-algebra tests are floating-point diagnostics; graph DP uses integer arithmetic.
"""
import numpy as np
from functools import lru_cache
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


if not __debug__: raise RuntimeError("Enable asserts")
@lru_cache(None)
def local(kind):
    block,removed,ports={
        'head':(H,[E],E),'mid':(G,[L,R],L+R),'cap':(C,[T],T),
        'ring':(H,[(2,16)],(16,2))}[kind]
    g=cut(block,removed)
    # Quotient by global bit complement
    ids=np.arange(1<<(len(g)-1),dtype=np.int32)
    scores=np.zeros(len(ids),np.int16)
    for i,j in edges(g):scores+=((ids>>i)^(ids>>j))&1
    keys=sum(((ids>>i)&1)<<j for j,i in enumerate(ports))
    tab={}
    for key in range(1<<len(ports)):
        idx=np.flatnonzero(keys==key)
        if not len(idx):continue
        ix=int(idx[scores[idx].argmax()])
        item=(int(scores[ix]),ix)
        tab[key]=item
        tab[key^((1<<len(ports))-1)]=(item[0],ix^((1<<len(g))-1))
    return tab
def optimize(k,isring):
    kinds=['ring']*k if isring else ['head']+['mid']*k+['cap']
    dp={(0,0):(0,[])}
    for j,kind in enumerate(kinds):
        nd={}
        for key,(val,bits) in local(kind).items():
            if isring:
                u,v=key&1,key>>1
                if j==0:u,v=v,u
            elif j==0:u,v=0,key
            else:u,v=key&3,key>>2
            for (start,prev),(score,seq) in dp.items():
                new=(u if j==0 else start,v)
                s=score+val+((prev^u).bit_count() if j else 0)
                if new not in nd or s>nd[new][0]:nd[new]=(s,seq+[bits])
        dp=nd
    opt,path=max((s+((u^v) if isring else 0),seq) for (u,v),(s,seq) in dp.items())
    g=ring(k)[0] if isring else make(G,L,R,k)
    bits=[v>>i&1 for v,t in zip(path,kinds) for i in range(20 if t in ('head','ring') else 12)]
    assert len(bits)==len(g) and sum(bits[i]^bits[j] for i,j in edges(g))==opt
    return g,bits,opt
def growth(g,bits):
    # signed surplus = cut edges - uncut edges from each vertex to chosen set
    seen={0};score=0;neutral=0;steps=[]
    while len(seen)<len(g):
        choices=[(sum(1 if bits[i]!=bits[j] else -1 for j in g[i]&seen),i)
                 for i in range(len(g)) if i not in seen and g[i]&seen]
        gain,i=max(choices)
        assert gain>=0
        if not gain:neutral+=1
        parent=min(g[i]&seen)
        steps.append((parent,i,1 if bits[parent]==bits[i] else -1))
        seen.add(i);score+=gain
    recon=[0]*len(g)
    for p,i,s in steps:recon[i]=recon[p]^int(s<0)
    assert recon==[b^bits[0] for b in bits]
    return neutral,score,steps
def lie(n,es):
    dim=2**n
    q=np.arange(dim)
    B=np.zeros((dim,dim))
    for i in range(n):B[q,q^(1<<i)]=1
    D=np.diag(sum(1-2*(((q>>i)^(q>>j))&1) for i,j in es))
    def span(seed,ops):
        basis=[]
        def add(x):
            x=x.astype(complex)
            for _ in range(2):
                for a in basis:x-=np.vdot(a,x).real*a
            t=np.linalg.norm(x)
            if t>1e-8:basis.append(x/t)
        for x in seed:add(x)
        for x in basis:
            for op in ops:add(op(x))
        return np.array(basis)
    U=span([np.ones(dim)],[lambda x:B@x,lambda x:D@x]).T
    b,c=(U.conj().T@a@U for a in (B,D))
    Q=span([b,c],[lambda x:1j*(b@x-x@b),lambda x:1j*(c@x-x@c)])
    # Split using the positive adjoint Casimir in trace metric.
    def ad(y):
        return (Q.conj().reshape(len(Q),-1)@(1j*(y@Q-Q@y)).reshape(len(Q),-1).T).real
    cas=sum(a.T@a for a in map(ad,Q))
    vals,V=np.linalg.eigh(cas)
    var=bulk=0.;ds=[]
    for value in np.unique(vals.round(6)):
        if value<1e-6:continue
        W=V[:,abs(vals-value)<1e-5]
        d=W.shape[1]
        mats=(W.T@Q.reshape(len(Q),-1)).reshape(d,len(b),len(b))
        # Group dimensions are Casimir multiplicities, possibly sums of equal factors.
        # Equal Casimir factors below are split via commutant if necessary.
        if d==len(b)**2-1:assert abs(value-2*len(b))<1e-5
        def describe(A):
            nonlocal var,bulk
            d=len(A)
            ds.append(d)
            u=np.sum(abs(A[:,0,0])**2)
            w=sum(abs(np.vdot(a,c))**2 for a in A)
            t=sum(np.linalg.norm(b@a-a@b)**2 for a in A)
            v=u*w/(d*len(es)**2)
            var+=v;bulk+=v*t/d
        if d<=25:
            eye=np.eye(d)
            ops=[W.T@ad(a)@W for a in (b,c)]
            M=np.vstack([np.kron(x,eye)-np.kron(eye,x.T) for x in ops])
            ev,evec=np.linalg.eigh(M.T@M)
            null=evec[:,ev<1e-7]
            z=(null@np.arange(1,null.shape[1]+1)).reshape(d,d)
            ee,ww=np.linalg.eigh((z+z.T)/2)
            vals2=np.unique(ee.round(6))
            assert len(vals2)==null.shape[1]
            for y in vals2:describe((ww[:,abs(ee-y)<1e-5].T@mats.reshape(d,-1)).reshape(-1,len(b),len(b)))
        else:
            assert d==len(b)**2-1
            describe(mats)
    low=min(ds)
    assert 1/(len(es)**2*low)-1e-8<=var<=4/np.sqrt(low)+1e-8
    assert bulk>=4/(len(es)**2*low**2)-1e-8
    print('cyclic, simple dimensions, V, bulk beta',len(b),sorted(ds),round(var,9),round(bulk,9))
if __name__=='__main__':
    for n,es in [(3,[(0,1),(1,2)]),(4,[(0,1),(1,2),(2,3),(0,3)]),
                 (5,[(i,j) for i in range(5) for j in range(i)]),
                 (4,[(0,1),(0,2),(1,2),(1,3)])]:
        lie(n,es)
    for kind,expected in [('head',[30,29,29,30]),('mid',[16,15,15,18,17,16,18,19,19,18,16,17,18,15,15,16]),('cap',[18,19,19,18]),('ring',[32,31,31,32])]:
        assert [local(kind)[i][0] for i in range(len(expected))]==expected
    for isring,ks in [(False,[0,6,12,18,24]),(True,[15,63])]:
        for k in ks:
            g,bits,opt=optimize(k,isring)
            neutral,s,steps=growth(g,bits)
            assert s==2*opt-2*len(g)
            assert opt==(33*k-1 if isring else (20*k+52 if k else 50))
            assert all(len(row)==4 for row in g)
            t=sum(len(g[i]&g[j]) for i,j in edges(g))
            penalty=[0,9/256,9/128,7/64]
            mean=0.5+3*np.sqrt(3)/32-sum(penalty[len(g[i]&g[j])] for i,j in edges(g))/len(edges(g))
            assert opt<=len(edges(g))-t/9+1e-8
            assert mean*len(edges(g))>=(0.5+3*np.sqrt(3)/32)*opt
            print('ring' if isring else 'chain',len(g),opt,2*len(g),neutral)

def asymmetric_test():
    # Floating point only. X_all-even computational basis (z + complement(z))/sqrt(2)
    es=[(0,1),(0,2),(1,2),(1,3),(2,4),(4,5)]
    q=np.arange(32)
    b=np.zeros((32,32))
    for i in range(6):
        v=q^(1<<i)
        b[q,np.minimum(v,v^63)]=1
    c=np.diag(sum(1-2*(((q>>i)^(q>>j))&1) for i,j in es))
    e,w=np.linalg.eigh(b+np.sqrt(2)*c)
    z=w.T@c@w
    i,j=np.triu_indices(32,1)
    sep=np.min(np.diff(np.sort(e[j]-e[i])))
    amp=np.min(np.abs(z[i,j]))
    assert min(sep,amp)>1e-6
    print('asymmetric 6 vertices: separation, min amplitude',sep,amp)
if __name__=='__main__':asymmetric_test()
