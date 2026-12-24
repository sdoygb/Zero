"""Exact workspace formula/planner for batched adjoint evaluation + tracemalloc validation."""
import sys,time,tracemalloc,numpy as np,networkx as nx
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
from lcqaoa import WeightedGraph,lightcone_gradient_adjoint

def peak_bytes(B,dim,p):
    # measured exact formula: float64 E+obs + (2p+5) complex128 arrays
    return 2*B*dim*8 + (2*p+5)*B*dim*16

def plan_workspace(prep,p,budget):
    plan=[]; max_peak=0
    for k,(E,obs,counts,dim) in prep.items():
        B=E.shape[0]
        if peak_bytes(1,dim,p)>budget:
            return None,peak_bytes(1,dim,p),'rejected_k%d_needs%d'%(k,peak_bytes(1,dim,p))
        per=B and peak_bytes(B,dim,p)
        # max rows fitting budget via formula B*dim*(16+ (2p+5)*16?) solve linear
        per_row=dim*(16 + (2*p+5)*16)
        rows=max(1,budget//per_row)
        rows=min(B,rows)
        nchunks=(B+rows-1)//rows
        chunk_peak=peak_bytes(rows,dim,p)
        max_peak=max(max_peak,chunk_peak)
        plan.append(dict(k=k,B=B,rows=rows,chunks=nchunks,dim=dim,peak=chunk_peak))
    return plan,max_peak,'ok'

def eval_with_plan(prep,p,betas,gammas,budget):
    plan,pk,st=plan_workspace(prep,p,budget)
    if st!='ok': return float('nan'),None,0,pk,st,plan
    tv=0.0; tg=np.zeros(2*p); chunks=0
    for item in plan:
        k=item['k']; E,obs,counts,dim=prep[k]; rows=item['rows']
        for s in range(0,E.shape[0],rows):
            e=E[s:s+rows];o=obs[s:s+rows];c=counts[s:s+rows]
            v,g=eval_adjoint({k:(e,o,c,dim)},p,betas,gammas);tv+=v;tg+=g;chunks+=1
    return tv,tg,chunks,pk,'ok',plan

if __name__=='__main__':
    for N,edges in [(16,[(i,j) for i in range(16) for j in range(i+1,16)]),(16,sorted(tuple(sorted(e)) for e in nx.random_regular_graph(3,16,seed=20261222).edges()))]:
        for p in [2,3]:
            prep=prepare(N,edges,p);betas=[0.37,0.21,0.11][:p];gz=[0.29,0.43,0.17][:p]
            for budget in [20*1024*1024, 60*1024*1024, 200*1024*1024]:
                t0=time.time();v,g,ch,pk,st,plan=eval_with_plan(prep,p,betas,gz,budget);dt=time.time()-t0
                tracemalloc.start();v2,g2=eval_adjoint(prep,p,betas,gz);cur,actual=tracemalloc.get_traced_memory();tracemalloc.stop()
                print(f'N{N} p{p} budget={budget//1024//1024}MB st={st} chunks={ch} pred={pk/1e6:.2f}MB actual_full={actual/1e6:.2f}MB time={dt:.4f}s dv={abs(v-v2):.2e}')
