"""Local depolarizing noise simulation for C6 p=2 QAOA gradient variance (density matrix, N=6)."""
import sys,json,numpy as np
N=6;dim=1<<N;x=np.arange(dim)
edges=[(i,(i+1)%N) for i in range(N)];m=len(edges)
E=np.zeros(dim);cut=np.zeros(dim)
for i,j in edges:
    zi=1-2*((x>>i)&1);zj=1-2*((x>>j)&1);E+=zi*zj;cut+=0.5*(1-zi*zj)
Cdiag=cut.astype(complex) if False else cut
# local Pauli matrices
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.array([[1,0],[0,-1]],complex)
def op_on(q,P):
    ops=[np.eye(2,dtype=complex)]*N;ops[q]=P
    out=ops[0]
    for a in ops[1:]: out=np.kron(out,a)
    return out
Xs=[op_on(q,X) for q in range(N)];Ys=[op_on(q,Y) for q in range(N)];Zs=[op_on(q,Z) for q in range(N)]
# mixer unitary exp(-i beta sum X) = tensor of rotations
def mixer_U(beta):
    c=np.cos(beta);s=np.sin(beta);R=np.array([[c,-1j*s],[-1j*s,c]],complex)
    out=R
    for _ in range(N-1): out=np.kron(out,R)
    return out
def apply_cost(dm,gamma):
    ph=np.exp(-1j*gamma*E);return (ph[:,None]*dm)*np.conj(ph)[None,:]
def apply_noise(dm,pn):
    if pn<=0:return dm
    for q in range(N):
        dm=(1-pn)*dm + (pn/3)*(Xs[q]@dm@Xs[q]+Ys[q]@dm@Ys[q]+Zs[q]@dm@Zs[q])
    return dm
def cost_exp(betas,gammas,pn):
    dm=np.ones((dim,dim),dtype=complex)/dim
    for l in range(2):
        dm=apply_cost(dm,gammas[l]);dm=apply_noise(dm,pn)
        U=mixer_U(betas[l]);dm=U@dm@U.conj().T;dm=apply_noise(dm,pn)
    return float(np.real(np.trace(dm*Cdiag)))
def grad(betas,gammas,pn,h=1e-3):
    out=[]
    for j in range(2):
        bp=betas.copy();bm=betas.copy();bp[j]+=h;bm[j]-=h
        out.append((cost_exp(bp,gammas,pn)-cost_exp(bm,gammas,pn))/(2*h))
    for j in range(2):
        gp=gammas.copy();gm=gammas.copy();gp[j]+=h;gm[j]-=h
        out.append((cost_exp(betas,gp,pn)-cost_exp(betas,gm,pn))/(2*h))
    return np.array(out)
if __name__=='__main__':
    rng=np.random.default_rng(20261223);samples=[(list(rng.uniform(0,2*np.pi,2)),list(rng.uniform(0,2*np.pi,2))) for _ in range(16)]
    out={}
    for pn in [0.0,0.01,0.05,0.1]:
        gs=[grad(b,g,pn) for b,g in samples];arr=np.array(gs);var=arr.var(axis=0)
        out[str(pn)]={'mean_var':float(var.mean()),'var_coords':var.tolist()}
        print('noise p',pn,'var',var,'mean',var.mean(),flush=True)
    json.dump(out,open('zero_noise_sim_20261223.json','w'),indent=1)
