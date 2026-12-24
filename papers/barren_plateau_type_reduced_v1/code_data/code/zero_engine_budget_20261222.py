"""Memory-budgeted adjoint evaluation via microbatching (simple budget control)."""
import sys,time,numpy as np,networkx as nx
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
from lcqaoa import WeightedGraph,lightcone_gradient_adjoint

def estimate_bytes_per_row(dim,p):
    # E/obs float64 + state/derivative/adjoint/temp complex128 conservative
    return int(dim*8*2 + dim*16*(2*p+6))

def eval_budget(prep,p,betas,gammas,memory_budget_bytes=None):
    tv=0.0; tg=np.zeros(2*p); chunks=0; max_bytes=0; status='ok'
    for k,(E,obs,counts,dim) in prep.items():
        B=E.shape[0]; bpr=estimate_bytes_per_row(dim,p)
        if memory_budget_bytes is None: rows=B
        else: rows=max(1,memory_budget_bytes//bpr)
        if memory_budget_bytes is not None and bpr>memory_budget_bytes:
            return float('nan'),None,0,max_bytes,'rejected_k%d_dim%d_needs%d'%(k,dim,bpr)
        for s in range(0,B,rows):
            e=E[s:s+rows]; o=obs[s:s+rows]; c=counts[s:s+rows]
            v,g=eval_adjoint({k:(e,o,c,dim)},p,betas,gammas)
            tv+=v; tg+=g; chunks+=1; max_bytes=max(max_bytes,len(c)*bpr)
    return tv,tg,chunks,max_bytes,status
if __name__=='__main__':
    for name,N,edges in [('rand3_16',16,sorted(tuple(sorted(e)) for e in nx.random_regular_graph(3,16,seed=20261222).edges())),('K16',16,[(i,j) for i in range(16) for j in range(i+1,16)])]:
        for p in [2,3]:
            prep=prepare(N,edges,p);betas=[0.37,0.21,0.11][:p];gz=[0.29,0.43,0.17][:p]
            t0=time.time();v0,g0=eval_adjoint(prep,p,betas,gz);t1=time.time()
            for budget in [None, 10*1024*1024, 2*1024*1024]:
                t=time.time();v,g,ch,pk,st=eval_budget(prep,p,betas,gz,budget);dt=time.time()-t
                print(f'{name} p{p} budget={budget}: status={st} chunks={ch} peak~{pk/1e6:.1f}MB t={dt:.4f}s dv={abs(v-v0):.2e}')
