#!/usr/bin/env python3
"""Zb120：非正交 21 构型的广义本征值 + 零模截断（不显式正交化）。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb115_2s import OV, Tgrid
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

def run(R=1.6, n_tei=400000, cut=1e-3):
    O,V=OV(R); T=Tgrid(R); H=T+V
    T6={}
    def get(i,j,k,l):
        key=tuple(sorted([tuple(sorted((i+1,j+1))),tuple(sorted((k+1,l+1)))]))
        if key not in T6:
            a=math.sqrt(alpha_for(i+1,j+1,R)*alpha_for(k+1,l+1,R))
            T6[key]=tei6_single(R,i+1,j+1,k+1,l+1,n=n_tei,alpha=a)
        return T6[key]
    n=6; CONFIGS=[(i,j) for i in range(n) for j in range(i,n)]
    def coeff(c):
        i,j=c
        return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
    m=len(CONFIGS); Ho=np.zeros((m,m)); Oo=np.zeros((m,m))
    for a,ca in enumerate(CONFIGS):
        for b,cb in enumerate(CONFIGS):
            hh=0; oo=0
            for (i,j),va in coeff(ca).items():
                for (k,l),vb in coeff(cb).items():
                    hh+=va*vb*(H[i,k]*O[j,l]+H[j,l]*O[i,k]+get(i,k,j,l))
                    oo+=va*vb*O[i,k]*O[j,l]
            Ho[a,b]=hh; Oo[a,b]=oo
    # truncate O's near-zero modes
    w,U=np.linalg.eigh(Oo)
    keep=[i for i in range(m) if w[i]>cut]
    P=U[:,keep]
    Hp=P.T@Ho@P; Op=P.T@Oo@P
    l,U2=np.linalg.eigh(Op)
    Sih=U2@np.diag(1/np.sqrt(l))@U2.T
    E=float(np.linalg.eigvalsh(Sih@Hp@Sih)[0])+1/R
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),"n_keep":len(keep),"Omin":round(float(w[0]),4)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb120_trunc.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
