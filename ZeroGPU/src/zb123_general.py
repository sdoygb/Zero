#!/usr/bin/env python3
"""Zb123：原始 21x21（O 由 6x6 构造，正定）的广义本征值。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb121_analytic5 import OV6
from zb115_2s import Tgrid
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

def run(R=1.6, n_tei=400000):
    O6=OV6(R,n=6000)
    from zb115_2s import OV as OV2
    O_,V=OV2(R)
    T=Tgrid(R); H=T+V
    T6={}
    def get(i,j,k,l):
        key=tuple(sorted([tuple(sorted((i+1,j+1))),tuple(sorted((k+1,l+1)))]))
        if key not in T6:
            a=math.sqrt(alpha_for(i,j,R)*alpha_for(k,l,R))
            T6[key]=tei6_single(R,i,j,k,l,n=n_tei,alpha=a)
        return T6[key]
    n=6; CONFIGS=[(i,j) for i in range(1,n+1) for j in range(i,n+1)]
    def coeff(c):
        i,j=c
        return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
    m=len(CONFIGS); Ho=np.zeros((m,m)); Oo=np.zeros((m,m))
    for a,ca in enumerate(CONFIGS):
        for b,cb in enumerate(CONFIGS):
            hh=0; oo=0
            for (i,j),va in coeff(ca).items():
                for (k,l),vb in coeff(cb).items():
                    hh+=va*vb*(H[i-1,k-1]*O6[j-1,l-1]+H[j-1,l-1]*O6[i-1,k-1]+get(i,k,j,l))
                    oo+=va*vb*O6[i-1,k-1]*O6[j-1,l-1]
            Ho[a,b]=hh+oo/R; Oo[a,b]=oo
    l,U=np.linalg.eigh(Oo)
    Sih=U@np.diag(1/np.sqrt(np.maximum(l,1e-12)))@U.T
    E=float(np.linalg.eigvalsh(Sih@Ho@Sih)[0])
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),"Omin":round(float(l[0]),6)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb123_general.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
