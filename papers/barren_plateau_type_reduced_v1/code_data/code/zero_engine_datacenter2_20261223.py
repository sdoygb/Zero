import numpy as np
"""Data-center topologies N25-36: own adjoint vs LC (p=1 Q5; p=2 torus)."""
import sys,time
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_datacenter_20261223 import hypercube_edges,torus_edges
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
from lcqaoa import WeightedGraph,lightcone_gradient_adjoint
if __name__=='__main__':
    N1,e1=hypercube_edges(5);N2,e2=torus_edges(5,5);N3,e3=torus_edges(6,6)
    cases=[('Q5 p1',N1,e1,1),('torus5x5 p2',N2,e2,2),('torus6x6 p2',N3,e3,2)]
    for name,N,edges,p in cases:
        betas=[0.37,0.21][:p];gz=[0.29,0.43][:p]
        t0=time.time();prep=prepare(N,edges,p);t1=time.time();v,g=eval_adjoint(prep,p,betas,gz);t2=time.time()
        lc=WeightedGraph(n=N,edges=tuple((i,j,1.0) for i,j in edges),objective='maxcut')
        t3=time.time();gr=lightcone_gradient_adjoint(lc,[-2*x for x in gz],betas,p=p,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64);t4=time.time()
        print(f'{name}: N={N} m={len(edges)} prep={t1-t0:.3f}s eval={t2-t1:.3f}s own={v:.10f} | LC t={t4-t3:.3f}s status={gr.status} val={gr.value:.10f} diff={abs(v-gr.value):.2e}',flush=True)
