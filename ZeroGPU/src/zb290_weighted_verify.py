"""Zero Zb289, Python >=3.10, standard library, put beside Zb286-288_verify.py."""
from fractions import Fraction as F
from zb289_sparse_verify import family, clifford_columns, apply
from zb283_verify import basis_add

def windows():
    for k in range(7):
        g=family(k)
        n=len(g)
        assert 3 in g[0] and 10 in g[0] and 10 not in g[3]
        M=clifford_columns(g)
        x=9<<n
        sig=[0]*n
        for t in range(6):
            for i in range(n):
                sig[i]|=((x>>(n+i))&1)<<t
            x=apply(M,x)
        assert sig[10]==12 and sig.count(12)==1
        assert [i for i,s in enumerate(sig) if s&1]==[0,3]
        print('window',k,'code at 10',sig[10])
    L=1
    for t in range(6):
        L=2*L+2*(4*t+1)
    assert 10*4+4*L+8 < 4000
    print('cost',L,48+4*L)
    for a in range(-50,51):
        for b in range(-2,3):
            assert (4*a+b==0)==(a==b==0)
    # Minimum of (c+w)^2/4 + (1/8+a/2)(c-w)^2 with c=1
    a=F(3,28)
    r=F(5,12)
    u=F(1,4)
    v=F(1,8)+a/2
    assert 4*u*v/(u+v)==r and v/4==a*r
    assert F(7,24)*(F(1,2)+2*a)==r/2
    assert F(1,32)>=F(7,24)*a
    assert F(1,3)>=F(7,24)
    print('recursion',r)
def ranks(k):
    g=family(k)
    n=len(g)
    cols=clifford_columns(g)
    # table lookup on bytes
    tabs=[]
    for j in range(0,len(cols),8):
        tab=[0]
        for col in cols[j:j+8]:
            tab+= [v^col for v in tab]
        tabs.append(tab)
    def step(x):
        y=0
        for t,b in zip(tabs,x.to_bytes(len(tabs),'little')):
            y^=t[b]
        return y
    rr=[]
    for i in range(1,n):
        d={n-1:(1<<n)-1}
        x=1^(1<<i)
        while basis_add(d,x):
            x=step(x)
        rr.append(len(d)-1)
    print('N, min rank, max rank',n,min(rr),max(rr))
    assert min(rr)>=k//3
if __name__=='__main__':
    windows()
    for k in range(0,25,6):
        ranks(k)
