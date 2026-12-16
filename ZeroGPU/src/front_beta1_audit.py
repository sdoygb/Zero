#!/usr/bin/env python3
"""逐条核验前层 beta_1 的 Parseval 归约与常数（对应 _staging/审计_前层beta1_20261212.md）。"""
import numpy as np, sys, json
sys.path.insert(0,'/Users/oygb/Downloads/Zero/ZeroGPU/src')
import networkx as nx
from qaoa_sweetspot_scan import cost_vec, SQ, phase, mixer

def transfer_beta(N,C,psi,edges):
    """full single-flip transfer coefficients beta_d(0) for the state psi (both ZY and YZ terms)."""
    s=1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1)
    idx=np.arange(2**N); out={}
    for (i,j) in edges:
        Ce=s[:,i]*s[:,j]
        for flip in (1<<i,1<<j):
            k=idx^flip; dC=C[k]-C; coh=np.conj(psi)*psi[k]
            for d in np.unique(dC[dC!=0]):
                m=np.where(dC==d)[0]
                out[int(d)]=out.get(int(d),0)+np.sum(coh[m]*(-1j*Ce[m]))
    return out

def Cbeta(N,C,b2,g1,g2,grid=64):
    psi0=np.ones(2**N,complex)/SQ(2**N)
    bs=np.linspace(0,2*np.pi,grid,endpoint=False); vals=[]
    for b1 in bs:
        psi=psi0
        for b,g in zip([b1,b2],[g1,g2]): psi=phase(psi,g,C); psi=mixer(psi,b,N)
        vals.append(np.real(np.vdot(psi,C*psi)))
    return bs,np.array(vals)

def run(tag,N,G):
    E=sorted(G.edges()); C=cost_vec(N,E); D=2 if tag=='cycle' else 3
    rng=np.random.default_rng(5)
    out={}
    # A2/A3: fit at folded beta_2=pi/2
    g1,g2=0.3,0.7
    bs,vals=Cbeta(N,C,np.pi/2,g1,g2)
    X=np.stack([np.sin(2*bs)*np.cos(2*bs), np.sin(2*bs)**2],axis=1)
    coef,res,_,_=np.linalg.lstsq(X,vals,rcond=None)
    Gy,Gyy=coef
    pred=(Gy**2+Gyy**2)/8
    out['A2_resid']=float(np.max(np.abs(X@coef-vals)))
    out['A3_var_formula']=float(pred); out['A3_var_direct']=float(vals.var())
    # A4: G_ZY(gamma) = sum_d beta_d(0)e^{-id gamma}; Parseval
    psi_ph=phase(np.ones(2**N,complex)/SQ(2**N),0.0,C)   # gamma=0 phase state = |+>
    b0=transfer_beta(N,C,psi_ph,E)
    # E_gamma G^2 vs sum |beta_d|^2 : build G(gamma) by sweeping gamma
    gs=np.linspace(0,2*np.pi,128,endpoint=False)
    Gv=[]
    for g in gs:
        psi=phase(np.ones(2**N,complex)/SQ(2**N),g,C)
        Gv.append(np.real(np.vdot(psi, sum([1j*0],)) if False else 0))
    # direct: G_ZY(gamma) from the Q operator with gamma-phase state
    def G_ZY(g):
        psi=phase(np.ones(2**N,complex)/SQ(2**N),g,C)
        # apply M_1 at beta=pi/4? Instead: G_ZY is the coefficient of sincos; use finite difference in beta at 0
        h=1e-6
        # C(beta) = G0 cos^2 + G_ZY sin cos + G_YY sin^2 ; derivative at beta=0 gives G_ZY
        def Cb(b):
            p2=mixer(psi,b,N); return np.real(np.vdot(p2,C*p2))
        return ((Cb(h)-Cb(-h))/(2*h))/2.0
    Gv=np.array([G_ZY(g) for g in gs])
    out['A4_EgammaG2']=float(np.mean(Gv**2))
    out['A4_sum_beta2']=float(sum(abs(v)**2 for k,v in b0.items() if k!=0))
    out['A5_beta2D']=float(abs(b0.get(2*D,0))); out['A5_target']=float(N*D*2.0**(-D))
    # B1: mixed variance
    def mixed(g1v,g2v):
        grid=48; bs2=np.linspace(0,2*np.pi,grid,endpoint=False); vv=[]
        h=1e-4
        for b1 in bs2:
            def en(b2):
                psi=np.ones(2**N,complex)/SQ(2**N)
                for b,g in zip([b1,b2],[g1v,g2v]): psi=phase(psi,g,C); psi=mixer(psi,b,N)
                return np.real(np.vdot(psi,C*psi))
            vv.append((en(np.pi/2+h)-en(np.pi/2-h))/(2*h))
        vv=np.array(vv); c=np.fft.fft(vv)/grid
        return float(np.sum(np.abs(c)**2))
    out['B1_mixed']=mixed(0.3,0.7); out['B1_bound']=20*N*N*D*D
    out['B2_var']=float(vals.var()); out['B2_bound']=(N*D/2)**2
    ok=(out['A2_resid']<1e-9 and abs(out['A3_var_formula']-out['A3_var_direct'])<1e-9
        and abs(out['A5_beta2D']-out['A5_target'])<1e-9
        and out['A4_EgammaG2']>=out['A4_sum_beta2']*0.999
        and out['B1_mixed']<=out['B1_bound'] and out['B2_var']<=out['B2_bound']+1e-9)
    out['tag']=tag; out['N']=N; out['ALL_PASS']=bool(ok)
    return out

if __name__=='__main__':
    res=[]
    for N in [6,8,10]:
        G=nx.cycle_graph(N); res.append(run('cycle',N,G))
    G=nx.random_regular_graph(3,8,seed=3); res.append(run('reg3',8,G))
    json.dump(res,open('/Users/oygb/Downloads/Zero/ZeroGPU/results/front_beta1_audit.json','w'),indent=1)
    for r in res:
        print(r['tag'],r['N'],'resid=%.2e'%r['A2_resid'],'A3 %.4f/%.4f'%(r['A3_var_formula'],r['A3_var_direct']),
              'A4 %.4f>=%.4f'%(r['A4_EgammaG2'],r['A4_sum_beta2']),'A5 %.4f/%.4f'%(r['A5_beta2D'],r['A5_target']),
              'B1 %.1f<=%.0f'%(r['B1_mixed'],r['B1_bound']),'B2 %.2f<=%.1f'%(r['B2_var'],r['B2_bound']),'PASS' if r['ALL_PASS'] else 'FAIL')
