"""Repeated timing benchmark (median/IQR) for own adjoint engine vs LC."""
import sys,time,json,numpy as np,networkx as nx
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
from lcqaoa import WeightedGraph,lightcone_gradient_adjoint
rng=None
cases=[]
for N in [8,12,16]:
    G=nx.random_regular_graph(3,N,seed=20261222);cases.append((f'rand3_{N}',N,sorted(tuple(sorted(e)) for e in G.edges())))
cases.append(('K16',16,[(i,j) for i in range(16) for j in range(i+1,16)]))
out={}
for name,N,edges in cases:
    p=2;betas=[0.37,0.21];gz=[0.29,0.43]
    prep=prepare(N,edges,p);lc=WeightedGraph(n=N,edges=tuple((i,j,1.0) for i,j in edges),objective='maxcut')
    # warmup
    v,gr=eval_adjoint(prep,p,betas,gz)
    lightcone_gradient_adjoint(lc,[-2*x for x in gz],betas,p=p,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64)
    to=[];tl=[]
    for _ in range(5 if name!='K16' else 3):
        t=time.perf_counter();eval_adjoint(prep,p,betas,gz);to.append(time.perf_counter()-t)
    for _ in range(5 if name!='K16' else 3):
        t=time.perf_counter();lightcone_gradient_adjoint(lc,[-2*x for x in gz],betas,p=p,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64);tl.append(time.perf_counter()-t)
    res={'own_times':to,'lc_times':tl,'own_median':float(np.median(to)),'own_iqr':float(np.percentile(to,75)-np.percentile(to,25)),'lc_median':float(np.median(tl)),'lc_iqr':float(np.percentile(tl,75)-np.percentile(tl,25)),'speedup':float(np.median(tl)/np.median(to))}
    out[name]=res;print(name,res,flush=True)
json.dump(out,open('timing_repeats_20261223.json','w'),indent=2)
