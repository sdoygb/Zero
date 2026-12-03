#!/usr/bin/env python3
"""Zb129：原子基 21 构型的解析 Gram–Schmidt（固定阈值）。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb115_2s import OV, Tgrid
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

CONFIGS=[(i,j) for i in range(1,7) for j in range(i,7)]
def coeff(c):
    i,j=c
    return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}

def run(R=1.6, n_tei=400000):
    O6,V=OV(R); T=Tgrid(R); H=T+V
    def get(i,j,k,l):
        a=math.sqrt(alpha_for(i,j,R)*alpha_for(k,l,R))
        return tei6_single(R,i,j,k,l,n=n_tei,alpha=a)
    def elem(I,J):
        hh=0; oo=0
        for (i,j),va in coeff(I).items():
            for (k,l),vb in coeff(J).items():
                hh+=va*vb*(H[i-1,k-1]*O6[j-1,l-1]+H[j-1,l-1]*O6[i-1,k-1]+get(i,k,j,l))
                oo+=va*vb*O6[i-1,k-1]*O6[j-1,l-1]
        return hh,oo
    n=21
    Ho=np.zeros((n,n)); Oo=np.zeros((n,n))
    for a in range(n):
        for b in range(n):
            Ho[a,b],Oo[a,b]=elem(CONFIGS[a],CONFIGS[b])
    # Gram-Schmidt on config space with fixed threshold
    keep=[]
    for a in range(n):
        v=Oo[:,a].copy()
        for u in keep:
            v-=u*(u@v)
        nrm=math.sqrt(float(v@v))
        if nrm>0.10:
            keep.append(v/nrm)
    P=np.array(keep).T  # 21 x m
    Hp=P.T@Ho@P; Op=P.T@Oo@P
    l,U=np.linalg.eigh(Op)
    Sih=U@np.diag(1/np.sqrt(np.maximum(l,1e-12)))@U.T
    E=float(np.linalg.eigvalsh(Sih@Hp@Sih)[0])+1/R
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),"m":len(keep),"Op_min":round(float(l[0]),5)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb129_gs21.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
