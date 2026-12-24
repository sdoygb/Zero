"""Real engineering instances: IEEE 30/57/118-bus power grid, p=1 QAOA exact vs LC + optimization."""
import sys,re,time,numpy as np,networkx as nx
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from scipy.optimize import minimize
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
from lcqaoa import WeightedGraph,lightcone_gradient_adjoint

def parse_case(path):
    txt=open(path).read();m=re.search(r'mpc\.branch\s*=\s*\[(.*?)\];',txt,re.S);edges=set();rows=0
    for line in m.group(1).splitlines():
        line=line.split('%')[0].strip()
        if not line: continue
        parts=line.replace(';',' ').split()
        if len(parts)>=4:
            try:
                f=int(float(parts[0]));t=int(float(parts[1]));st=int(float(parts[10])) if len(parts)>10 else 1
            except: continue
            if st==0 or f==t: continue
            rows+=1;edges.add(tuple(sorted((min(f,t)-1,max(f,t)-1))))
    N=max(max(e) for e in edges)+1
    return N,sorted(edges),rows
def greedy_cut(N,edges,trials=100,seed=1):
    G=nx.Graph();G.add_nodes_from(range(N));G.add_edges_from(edges);best=0;rng=np.random.default_rng(seed)
    for _ in range(trials):
        x={v:int(rng.integers(0,2)) for v in range(N)}
        improved=True
        while improved:
            improved=False
            for v in range(N):
                old=sum(1 for u in G[v] if u in x and x[u]!=x[v])
                new=sum(1 for u in G[v] if u in x and x[u]==x[v])
                if new>old: x[v]^=1;improved=True
        cut=sum(1 for u,v in edges if x[u]!=x[v]);best=max(best,cut)
    return best
if __name__=='__main__':
    for n in [30,57,118]:
        N,edges,branches=parse_case(f'ieee_case{n}.m');m=len(edges)
        t0=time.time();prep=prepare(N,edges,1);t_prep=time.time()-t0
        betas=[0.37];gammas=[0.29]
        t1=time.time();v,g=eval_adjoint(prep,1,betas,gammas);t_eval=time.time()-t1
        lc=WeightedGraph(n=N,edges=tuple((i,j,1.0) for i,j in edges),objective='maxcut')
        t2=time.time();gr=lightcone_gradient_adjoint(lc,[-2*x for x in gammas],betas,p=1,prefer_gpu=False,max_k=24,complex_dtype=np.complex128,float_dtype=np.float64);t_lc=time.time()-t2
        # optimize p1 10 starts
        rng=np.random.default_rng(20261223);best=-1;vals=[];tt=time.time()
        def obj(z):
            vv,gg=eval_adjoint(prep,1,[z[0]],[z[1]]);return -vv,-np.array(gg)
        for s in range(10):
            z0=rng.uniform(0,2*np.pi,2)
            res=minimize(obj,z0,jac=True,method='BFGS',options={'gtol':1e-7,'maxiter':60})
            vals.append(-res.fun);best=max(best,-res.fun)
        cutopt=best;greedy=greedy_cut(N,edges,100,seed=1)
        kmax=max(k for k,v in prep.items());ng=sum(v[0].shape[0] for v in prep.values())
        print(f'IEEE{n}: N={N} branches={branches} edges={m} max_degree={max(dict(nx.Graph(edges).degree()).values())} p1 groups={ng} kmax={kmax} prep={t_prep:.3f}s eval={t_eval:.4f}s LC={t_lc:.4f}s val={v:.8f} diff={abs(v-gr.value):.2e} opt_cut={cutopt:.6f} greedy_cut={greedy} ratio_to_greedy={cutopt/greedy:.4f} BFGS_vals={[round(x,4) for x in vals]} opt_time={time.time()-tt:.2f}s',flush=True)
