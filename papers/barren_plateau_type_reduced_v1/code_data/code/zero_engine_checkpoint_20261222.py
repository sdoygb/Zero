"""Checkpoint/recompute adjoint mode: store final state only, recompute forward states in backward."""
import sys,time,numpy as np,networkx as nx
sys.path.append('.'); sys.path.append('vendor_lcqaoa')
from zero_engine_adjoint_grad_20261222 import prepare,mixer,xsum

def eval_recompute(prep,p,betas,gammas):
    tv=0.0; gb=np.zeros(p); gg=np.zeros(p)
    for k,(E,obs,counts,dim) in prep.items():
        B=E.shape[0]; sqrtdim=np.sqrt(dim)
        psi=np.ones((B,dim),dtype=complex)/sqrtdim
        # forward final state
        for l in range(p):
            psi=psi*np.exp(-1j*gammas[l]*E)
            psi=mixer(psi,betas[l],k)
        final_psi=psi
        vals=np.sum(obs*np.abs(final_psi)**2,axis=1); tv+=float(np.sum(vals*counts))
        adj=obs*final_psi
        for l in range(p-1,-1,-1):
            # recompute forward from initial to after_c[l], after_l[l]
            cur=np.ones((B,dim),dtype=complex)/sqrtdim
            for j in range(l+1):
                cur=cur*np.exp(-1j*gammas[j]*E)
                if j==l: after_c=cur.copy()
                cur=mixer(cur,betas[j],k)
                if j==l: after_l=cur.copy()
            db=-1j*xsum(after_l,k)
            gb_l=2*np.real(np.sum(np.conj(adj)*db,axis=1)); gb[l]+=float(np.dot(gb_l,counts))
            adj=mixer(adj,-betas[l],k)
            dg=-1j*E*after_c
            gg_l=2*np.real(np.sum(np.conj(adj)*dg,axis=1)); gg[l]+=float(np.dot(gg_l,counts))
            adj=adj*np.exp(1j*gammas[l]*E)
    return tv,np.concatenate([gb,gg])

if __name__=='__main__':
    from zero_engine_adjoint_grad_20261222 import eval_adjoint
    for name,N,edges in [('rand3_16',16,sorted(tuple(sorted(e)) for e in nx.random_regular_graph(3,16,seed=20261222).edges())),('K16',16,[(i,j) for i in range(16) for j in range(i+1,16)])]:
        for p in [2,3]:
            prep=prepare(N,edges,p);betas=[0.37,0.21,0.11][:p];gz=[0.29,0.43,0.17][:p]
            t0=time.time();v0,g0=eval_adjoint(prep,p,betas,gz);t1=time.time()
            t2=time.time();v,g=eval_recompute(prep,p,betas,gz);t3=time.time()
            print(f'{name} p{p}: adj={t1-t0:.4f}s recompute={t3-t2:.4f}s dV={abs(v-v0):.2e} dG={np.max(np.abs(g-g0)):.2e}')
