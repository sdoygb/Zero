"""Zero-theory optimization: p=1 closed form (triangle-free edge) + p=2 edge-transitive type scaling."""
import math,time,sys,numpy as np
sys.path.append('.')
# p=1 closed form for an edge (u,v) with no common neighbors:
# <ZZ> = cos2b sin2b (cos2g^{d_u-1}+cos2g^{d_v-1}) sin2g ; cut=(1-<ZZ>)/2
def p1_edge_cut(d_u,d_v,beta,gamma):
    c=math.cos(2*beta); s=math.sin(2*beta); cg=math.cos(2*gamma); sg=math.sin(2*gamma)
    zz=c*s*(cg**(d_u-1)+cg**(d_v-1))*sg
    return (1-zz)/2
def torus_closed(n,p,beta=0.37,gamma=0.29,p2_per_edge=None):
    N=n*n; m=2*N
    if p==1:
        return m*p1_edge_cut(4,4,beta,gamma)
    if p==2:
        return m*p2_per_edge
    raise ValueError
if __name__=='__main__':
    # validate p1 formula against cone engine for torus6x6 and Q5
    import networkx as nx
    sys.path.append('vendor_lcqaoa')
    from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
    from zero_engine_datacenter_20261223 import hypercube_edges,torus_edges
    for name,N,edges,p in [('torus6x6',*torus_edges(6,6),1),('Q5',*hypercube_edges(5),1)]:
        prep=prepare(N,edges,p);v,g=eval_adjoint(prep,p,[0.37],[0.29])
        f=sum(p1_edge_cut(4 if name=='torus6x6' else 5,4 if name=='torus6x6' else 5,0.37,0.29) for _ in edges)
        print(name,'cone',v,'formula',f,'diff',abs(v-f))
    # p2 per-edge from N36 torus cone value
    N36,edges36=torus_edges(6,6);prep=prepare(N36,edges36,2);v36,g=eval_adjoint(prep,2,[0.37,0.21],[0.29,0.43])
    per_edge=v36/len(edges36)
    print('p2 torus per-edge',per_edge,'N36 total',v36)
    # N scan: n=6,8,10,12,16,20,32,50,100,200 => N up to 40000
    print('n,N,m,p1_E,time_p1,p2_E,time_p2')
    for n in [6,8,10,12,16,20,32,50,100,200]:
        N=n*n;m=2*N
        t0=time.perf_counter();e1=torus_closed(n,1);t1=time.perf_counter()
        t2=time.perf_counter();e2=torus_closed(n,2,p2_per_edge=per_edge);t3=time.perf_counter()
        print(n,N,m,f'{e1:.12f}',f'{(t1-t0)*1e6:.3f}us',f'{e2:.12f}',f'{(t3-t2)*1e6:.3f}us')
