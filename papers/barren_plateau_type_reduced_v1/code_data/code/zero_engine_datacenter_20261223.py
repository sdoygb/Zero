"""Production-like data-center interconnects: 5-cube Q5 (N32) and 6x6 torus (N36) MaxCut vs LC."""
import sys,time,itertools,numpy as np
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_topology_validate_20261222 import validate_groups
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
from lcqaoa import WeightedGraph,lightcone_gradient_adjoint

def hypercube_edges(d):
    N=1<<d; E=[]
    for v in range(N):
        for b in range(d):
            u=v^(1<<b)
            if v<u: E.append((v,u))
    return N,sorted(E)
def torus_edges(n,m):
    E=set()
    for i in range(n):
        for j in range(m):
            v=i*m+j
            E.add((v,((i+1)%n)*m+j)); E.add((v,i*m+(j+1)%m))
    E=sorted((min(a,b),max(a,b)) for a,b in E)
    return n*m,E
if __name__=='__main__':
    for name,N,edges in [('Q5',*hypercube_edges(5)),('torus6x6',*torus_edges(6,6))]:
        p=2;betas=[0.37,0.21];gz=[0.29,0.43]
        ng,checked,coll=validate_groups(N,edges,p)
        t0=time.time();prep=prepare(N,edges,p);t_prep=time.time()-t0
        t1=time.time();v,g=eval_adjoint(prep,p,betas,gz);t_eval=time.time()-t1
        lc=WeightedGraph(n=N,edges=tuple((i,j,1.0) for i,j in edges),objective='maxcut')
        t2=time.time();gr=lightcone_gradient_adjoint(lc,[-2*x for x in gz],betas,p=p,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64);t3=time.time()
        print(f'{name}: N={N} m={len(edges)} groups={ng} iso_checked={checked} coll={coll} prep={t_prep:.3f}s eval={t_eval:.3f}s own={v:.10f} | LC t={t3-t2:.3f}s val={gr.value:.10f} status={gr.status} diff={abs(v-gr.value):.2e}')
