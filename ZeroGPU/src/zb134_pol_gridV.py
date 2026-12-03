#!/usr/bin/env python3
"""Zb134：2p 极化的改善（网格 V，3 函数 vs 4 函数）。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb130_analyticO import overlap
from zb115_2s import Tgrid
from zb132_V6grid import run as gridV
import zb113_h2_fci as z

def run(R=1.6, n_tei=1500000):
    O4=np.eye(4)
    for (i,j,c1,k1,c2,k2) in [(0,1,'a','1s','b','1s'),(0,3,'a','1s','b','2p'),(1,2,'b','1s','a','2p'),(2,3,'a','2p','b','2p')]:
        v=overlap(R,c1,k1,c2,k2); O4[i,j]=O4[j,i]=v
    V4=np.array(gridV(R,n=240))[:4,:4]
    T=Tgrid(R)[:4,:4]
    H=T+V4
    tab=z.tei_table(R,n=n_tei)
    # 4 functions
    Ho4,Oo4=z.build_10(O4,H,tab,R)
    # 3 functions: subset configs with index<=3 only
    import zb113_h2_fci as zz
    CONFIGS=[(1,1),(1,2),(2,2),(1,3),(2,3),(3,3)]
    def coeff(c):
        i,j=c
        return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
    def build(CONF):
        n=len(CONF); Ho=np.zeros((n,n)); Oo=np.zeros((n,n))
        for a,ca in enumerate(CONF):
            for b,cb in enumerate(CONF):
                hh=0; oo=0
                for (i,j),va in coeff(ca).items():
                    for (k,l),vb in coeff(cb).items():
                        hh+=va*vb*(H[i-1,k-1]*O4[j-1,l-1]+H[j-1,l-1]*O4[i-1,k-1]+z.get(tab,i,k,j,l))
                        oo+=va*vb*O4[i-1,k-1]*O4[j-1,l-1]
                Ho[a,b]=hh+oo/R; Oo[a,b]=oo
        return Ho,Oo
    def energy(Ho,Oo):
        l,U=np.linalg.eigh(Oo)
        S=U@np.diag(1/np.sqrt(np.maximum(l,1e-12)))@U.T
        return float(np.linalg.eigvalsh(S@Ho@S)[0])
    E3=energy(*build(CONFIGS))
    E4=energy(Ho4,Oo4)
    return {"E_3f":round(E3,5),"E_4f":round(E4,5),"improvement_eV":round((E3-E4)*27.2114,3)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb134_pol_gridV.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
