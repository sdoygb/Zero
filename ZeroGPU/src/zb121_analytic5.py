#!/usr/bin/env python3
"""Zb121：σu 解析缩编（6→5 维）的 15 构型 FCI（不做数值 Löwdin）。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

C2P=1/(4*math.sqrt(2*math.pi)); C2S=1/(2*math.sqrt(2*math.pi))

def OV6(R, n=4000):
    mu=np.linspace(1,40,n); nu=np.linspace(-1,1,n)
    MU,NU=np.meshgrid(mu,nu,indexing='ij')
    ra=(R/2)*(MU+NU); rb=(R/2)*(MU-NU)
    jac=(R**3/8)*(MU**2-NU**2)*2*np.pi
    cta=(MU*NU+1)/(MU+NU+1e-9); ctb=(MU*NU-1)/(MU-NU+1e-9)
    f=[np.exp(-ra)/math.sqrt(math.pi),np.exp(-rb)/math.sqrt(math.pi),
       C2P*ra*np.exp(-ra/2)*cta,C2P*rb*np.exp(-rb/2)*ctb,
       C2S*(1-ra/2)*np.exp(-ra/2),C2S*(1-rb/2)*np.exp(-rb/2)]
    dmu=mu[1]-mu[0]; dnu=nu[1]-nu[0]
    O=np.zeros((6,6))
    for i in range(6):
        for j in range(6):
            O[i,j]=float(np.sum(f[i]*f[j]*jac)*dmu*dnu)
    return O

def build_C(R, n=4000):
    O=OV6(R,n)
    S=O[0,1]; S2=O[4,5]; Sp=O[2,3]; O15=O[0,5]
    # 6 functions: 0=1s_a,1=1s_b,2=2p_a,3=2p_b,4=2s_a,5=2s_b
    # 5 MOs: 0=σg1s,1=σu1s,2=σg2p,3=σu2p,4=tilde σu2s
    C=np.zeros((6,5))
    C[0,0]=C[1,0]=1/math.sqrt(2*(1+S))
    C[0,1]=1/math.sqrt(2*(1-S)); C[1,1]=-1/math.sqrt(2*(1-S))
    C[2,2]=C[3,2]=1/math.sqrt(2*(1+Sp))
    C[2,3]=1/math.sqrt(2*(1-Sp)); C[3,3]=-1/math.sqrt(2*(1-Sp))
    # tilde σu2s: (σu2s - c σu1s)/sqrt(1-c^2)
    c=(-2*O15)/(math.sqrt(2*(1-S))*math.sqrt(2*(1-S2)))
    nu2s=1/math.sqrt(2*(1-S2))
    C[4,4]=nu2s/math.sqrt(1-c*c); C[5,4]=-nu2s/math.sqrt(1-c*c)
    C[:,4]-= (c/math.sqrt(1-c*c))*C[:,1]
    return C,O,S

def run(R=1.6, n_tei=400000):
    C,O,S=build_C(R)
    Op=C.T@O@C
    print("O' diag",np.round(np.diag(Op),4),"eigmin",round(float(np.linalg.eigvalsh(Op)[0]),4))
    # h in 6x6 (T+V): use Tgrid and V from OV? build from Tgrid + V ellipsoid
    from zb115_2s import Tgrid, OV
    O_,V=OV(R); T=Tgrid(R); H=T+V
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
    n=5; CONFIGS=[(i,j) for i in range(n) for j in range(i,n)]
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
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),"Oprime_min":round(float(np.linalg.eigvalsh(Op)[0]),4)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb121_analytic5.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
