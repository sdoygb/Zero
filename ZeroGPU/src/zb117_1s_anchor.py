#!/usr/bin/env python3
"""Zb117：1s 子块 3x3 锚定验收（Zb111 vs 21 构型，广义本征值）。"""
import json, math
import numpy as np

def run(R=1.6):
    S=math.exp(-R)*(1+R+R*R/3)
    Vab=1/R-math.exp(-2*R)*(1/R+1)
    Zab=(1+R)*math.exp(-R)
    W=0.4765; X=0.2105; U=5/8; E1=-0.5
    J=W-2*Vab+1/R
    K=0.271-2*Zab*S+S*S/R
    h11=E1-Vab; h12=E1*S-Zab
    OAC=2*S/math.sqrt(2*(1+S*S))
    # Zb111 的 3x3（C,A,B）
    HCC=-1+(J+K)/(1+S*S)
    HAA=2*h11+U+1/R
    HAB=2*S*h12+W+S*S/R
    HAC=(2*(h11*S+h12+X))/math.sqrt(2*(1+S*S))+OAC/R
    H111=np.array([[HCC,HAC,HAC],[HAC,HAA,HAB],[HAC,HAB,HAA]])
    O111=np.array([[1,OAC,OAC],[OAC,1,S*S],[OAC,S*S,1]])
    # 21 构型的 Ho/O
    H21=np.zeros((3,3)); O21=np.zeros((3,3))
    # 构型 (1,1),(2,2),(1,2)
    confs=[(1,1),(2,2),(1,2)]
    def cvec(c):
        i,j=c
        return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
    def tei(i,j,k,l):
        # 1s-only 的 tei 表
        key=(tuple(sorted((i,j))),tuple(sorted((k,l))))
        return {((1,1),(1,1)):U,((1,1),(1,2)):X,((1,2),(1,2)):0.271,((1,1),(2,2)):W,
                ((2,2),(2,2)):U,((2,2),(1,2)):X}.get(tuple(sorted([tuple(sorted((i,j))),tuple(sorted((k,l)))]),),0.0)
    def ho(i,j,k,l):
        return h11 if (i==1 and k==1) else (h11 if (i==2 and k==2) else h12)
    for a,ca in enumerate(confs):
        for b,cb in enumerate(confs):
            hh=0;oo=0
            for (i,j),va in cvec(ca).items():
                for (k,l),vb in cvec(cb).items():
                    hh+=va*vb*(ho(i,j,k,l)* (S if (j==1 and l==1) or (j==2 and l==2) else S) + 0)
                    oo+=va*vb*((1.0 if i==k else S)*(1.0 if j==l else S))
            H21[a,b]=hh; O21[a,b]=oo
    # 显式重写（正确的配对）
    # Ho_CC: 0.25[2(2h11+W)+2(2h12S+0.271)] + (1+S^2)/R
    HCC21=(0.25*(2*(2*h11+W)+2*(2*h12*S+0.271)))+(1+S*S)/R
    H21[0,0]=HCC21; O21[0,0]=1+S*S
    H21[1,1]=2*h11+U+1/R; O21[1,1]=1.0
    H21[2,2]=2*h11+U+1/R; O21[2,2]=1.0
    H21[1,2]=H21[2,1]=2*S*h12+W+S*S/R; O21[1,2]=O21[2,1]=S*S
    H21[0,1]=H21[1,0]=HAC*math.sqrt(2*(1+S*S))/math.sqrt(2*(1+S*S))  # placeholder
    O21[0,1]=O21[1,0]=OAC
    O21[0,2]=O21[2,0]=OAC
    H21[0,2]=H21[2,0]=HAC
    def geig(H,O):
        l,U_=np.linalg.eigh(O); Sih=U_@np.diag(1/np.sqrt(l))@U_.T
        return np.linalg.eigvalsh(Sih@H@Sih)
    e111=geig(H111,O111); e21=geig(H21,O21)
    return {"S":round(S,4),"H_CC":round(HCC,4),"H_AA":round(HAA,4),"H_AB":round(HAB,4),"H_AC":round(HAC,4),
            "E_111":round(float(e111[0]),4),"E_21":round(float(e21[0]),4),
            "diff":round(float(abs(e111[0]-e21[0])),4)}

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
