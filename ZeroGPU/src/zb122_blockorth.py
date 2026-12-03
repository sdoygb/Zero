#!/usr/bin/env python3
"""Zb122：σg/σu 分块（3x3）解析正交化后的 21 构型 FCI。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb121_analytic5 import OV6
from zb115_2s import OV, Tgrid
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

def orth_block(O6, idx):
    S=O6[np.ix_(idx,idx)]
    w,U=np.linalg.eigh(S)
    X=U@np.diag(1/np.sqrt(np.maximum(w,1e-9)))
    return X, w

def run(R=1.6, n_tei=400000, cut=1e-3):
    O6=OV6(R)
    from zb115_2s import OV as OV2
    O_,V=OV2(R); T=Tgrid(R); H=T+V
    # sigma_g block: (1s_a+1s_b), (2p_a+2p_b), (2s_a+2s_b) -> indices 0,1 / 2,3 / 4,5
    # sigma_u block: (1s_a-1s_b), (2p_a-2p_b), (2s_a-2s_b)
    Cg=np.zeros((6,3)); Cu=np.zeros((6,3))
    S=O6[0,1]; S2=O6[4,5]; Sp=O6[2,3]
    Cg[0,0]=Cg[1,0]=1/math.sqrt(2*(1+S))
    Cg[2,1]=Cg[3,1]=1/math.sqrt(2*(1+Sp))
    Cg[4,2]=Cg[5,2]=1/math.sqrt(2*(1+S2))
    Cu[0,0]=1/math.sqrt(2*(1-S)); Cu[1,0]=-1/math.sqrt(2*(1-S))
    Cu[2,1]=1/math.sqrt(2*(1-Sp)); Cu[3,1]=-1/math.sqrt(2*(1-Sp))
    Cu[4,2]=1/math.sqrt(2*(1-S2)); Cu[5,2]=-1/math.sqrt(2*(1-S2))
    # orthogonalize: sigma_g block first, then project sigma_u onto sigma_g
    Sg=Cg.T@O6@Cg
    wg,Ug=np.linalg.eigh(Sg); Xg=Ug@np.diag(1/np.sqrt(wg))
    Cg=Cg@Xg
    Cu=Cu-Cg@(Cg.T@O6@Cu)
    Su=Cu.T@O6@Cu
    wu,Uu=np.linalg.eigh(Su)
    keep=[i for i in range(3) if wu[i]>1e-3]
    Xu=Uu[:,keep]@np.diag(1/np.sqrt(wu[keep]))
    Cu=Cu@Xu
    C=np.hstack([Cg,Cu])
    n=C.shape[1]
    # euclidean normalize first, then O-normalize
    for j in range(n):
        en=float(np.linalg.norm(C[:,j]))
        if en>1e-12: C[:,j]/=en
    for j in range(n):
        nrm=math.sqrt(C[:,j]@O6@C[:,j])
        if nrm>1e-12: C[:,j]/=nrm
    Op=C.T@O6@C
    hp=C.T@H@C
    T6={}
    def get(i,j,k,l):
        key=tuple(sorted([tuple(sorted((i+1,j+1))),tuple(sorted((k+1,l+1)))]))
        if key not in T6:
            a=math.sqrt(alpha_for(i+1,j+1,R)*alpha_for(k+1,l+1,R))
            T6[key]=tei6_single(R,i+1,j+1,k+1,l+1,n=n_tei,alpha=a)
        return T6[key]
    def T4(p,q,r,s):
        tot=0
        for i in range(6):
            for j in range(6):
                for k in range(6):
                    for l in range(6):
                        tot+=C[i,p]*C[j,q]*C[k,r]*C[l,s]*get(i,j,k,l)
        return tot
    CONFIGS=[(i,j) for i in range(n) for j in range(i,n)]
    def coeff(c):
        i,j=c
        return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
    m=len(CONFIGS); Ho=np.zeros((m,m)); Oo=np.zeros((m,m))
    for a,ca in enumerate(CONFIGS):
        for b,cb in enumerate(CONFIGS):
            hh=0; oo=0
            for (i,j),va in coeff(ca).items():
                for (k,l),vb in coeff(cb).items():
                    hh+=va*vb*(hp[i,k]*(1.0 if j==l else 0.0)+hp[j,l]*(1.0 if i==k else 0.0)+T4(i,k,j,l))
                    oo+=va*vb*((1.0 if i==k else 0.0)*(1.0 if j==l else 0.0))
            Ho[a,b]=hh+oo/R; Oo[a,b]=oo
    E=float(np.linalg.eigvalsh(Ho)[0])
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),"Omin":round(float(np.linalg.eigvalsh(Op)[0]),4)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb122_blockorth.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
