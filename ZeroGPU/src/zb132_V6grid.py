#!/usr/bin/env python3
"""Zb132：3D 网格的 6 函数 V 矩阵（独立判据）。"""
import json, math, sys
import numpy as np

def run(R=1.6, n=280, L=9.0):
    C2P=1/(4*math.sqrt(2*math.pi)); C2S=1/(2*math.sqrt(2*math.pi))
    x=np.linspace(-L,L,n); y=x; z=x
    X,Y,Z=np.meshgrid(x,y,z,indexing='ij')
    za=Z+R/2; zb=Z-R/2
    ra=np.sqrt(X**2+Y**2+za**2); rb=np.sqrt(X**2+Y**2+zb**2)
    f=[np.exp(-ra)/math.sqrt(math.pi), np.exp(-rb)/math.sqrt(math.pi),
       C2P*za*np.exp(-ra/2), C2P*zb*np.exp(-rb/2),
       C2S*(1-ra/2)*np.exp(-ra/2), C2S*(1-rb/2)*np.exp(-rb/2)]
    w=-(1/ra+1/rb)
    d=x[1]-x[0]
    V=np.zeros((6,6))
    for i in range(6):
        for j in range(i,6):
            v=float(np.sum(f[i]*f[j]*w)*d**3)
            V[i,j]=V[j,i]=v
    return V.tolist()

if __name__=="__main__":
    V=run(1.6)
    np.set_printoptions(precision=3,suppress=True)
    print(np.array(V))
    with open("ZeroGPU/results/zb132_V6grid.json","w") as fh: json.dump(V,fh)
