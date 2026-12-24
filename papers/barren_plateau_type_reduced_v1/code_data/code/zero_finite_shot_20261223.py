"""Finite-shot parameter-shift gradient SNR on random3 N=8 p=2 MaxCut."""
import sys,time,json,numpy as np,networkx as nx
sys.path.append('.')
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
N=8;G=nx.random_regular_graph(3,N,seed=20261222);edges=sorted(tuple(sorted(e)) for e in G.edges());m=len(edges)
# dense exact state/cut distribution
dim=1<<N;x=np.arange(dim)
E=np.zeros(dim)
for i,j in edges:
    zi=1-2*((x>>i)&1);zj=1-2*((x>>j)&1);E+=zi*zj
cut=(m-E)/2
def state_probs(betas,gammas):
    psi=np.ones(dim,dtype=complex)/np.sqrt(dim)
    for l in range(2):
        psi*=np.exp(-1j*gammas[l]*E)
        c=np.cos(betas[l]);s=np.sin(betas[l])
        for q in range(N):
            step=1<<q;block=step<<1;high=dim//block
            a=psi.reshape(high,2,step);a0=a[:,0,:].copy();a1=a[:,1,:].copy()
            a[:,0,:]=c*a0-1j*s*a1;a[:,1,:]=c*a1-1j*s*a0;psi=a.reshape(dim)
    return np.abs(psi)**2
def cut_var(betas,gammas):
    p=state_probs(betas,gammas);mean=float(np.dot(p,cut));var=float(np.dot(p,cut*cut)-mean*mean);return mean,var
if __name__=='__main__':
    rng=np.random.default_rng(20261223);prep=prepare(N,edges,2)
    # structural gradient variance over random parameters (64 pts)
    grads=[];vars_cut=[]
    for _ in range(64):
        b=[float(x) for x in rng.uniform(0,2*np.pi,2)];g=[float(x) for x in rng.uniform(0,2*np.pi,2)]
        _,gr=eval_adjoint(prep,2,b,g);grads.append(gr)
        vars_cut.append(cut_var(b,g)[1])
    grads=np.array(grads);struct=grads.var(axis=0)
    # average cut variance at beta-shifted states for parameter-shift gradient of beta1/beta2
    shifted_vars=[]
    for _ in range(32):
        b=[float(x) for x in rng.uniform(0,2*np.pi,2)];g=[float(x) for x in rng.uniform(0,2*np.pi,2)]
        vp=cut_var([b[0]+np.pi/2,b[1]],g)[1];vm=cut_var([b[0]-np.pi/2,b[1]],g)[1];shifted_vars.append((vp+vm)/2)
    cutvar_shift=float(np.mean(shifted_vars))
    out={'N':N,'m':m,'structural_grad_var':struct.tolist(),'cut_var_shift_avg':cutvar_shift,'shot':{}}
    print('structural grad var',struct,'cut var avg shifted',cutvar_shift)
    # parameter shift: dC/dbeta=(C(+pi/2)-C(-pi/2))/2; independent S-shot batches
    for S in [10,100,1000,10000,100000]:
        vshot=cutvar_shift/(2*S)  # (Var+ + Var-)/(4S)
        snr=float(struct[0]/vshot)
        out['shot'][str(S)]={'shot_grad_var_beta1':vshot,'SNR_structural_over_shot':snr}
        print('S',S,'shot var',vshot,'SNR',snr)
    json.dump(out,open('zero_finite_shot_20261223.json','w'),indent=1)
