#!/usr/bin/env python3
"""Zb116：椭球坐标 6D 的交叉中心 tei（6 函数，含 2s）。"""
import json, math
import numpy as np

RNG = np.random.default_rng(61)
C2P = 1/(4*math.sqrt(2*math.pi)); C2S = 1/(2*math.sqrt(2*math.pi))

def sphp(R, MU, NU):
    ra = (R/2)*(MU+NU); rb = (R/2)*(MU-NU)
    cta = (MU*NU+1)/(MU+NU+1e-9); ctb = (MU*NU-1)/(MU-NU+1e-9)
    return ra, rb, cta, ctb

def ph(R, MU, NU, PH, i):
    ra, rb, cta, ctb = sphp(R, MU, NU)
    if i==1: return np.exp(-ra)/math.sqrt(math.pi)
    if i==2: return np.exp(-rb)/math.sqrt(math.pi)
    if i==3: return C2P*ra*np.exp(-ra/2)*cta
    if i==4: return C2P*rb*np.exp(-rb/2)*ctb
    if i==5: return C2S*(1-ra/2)*np.exp(-ra/2)
    return C2S*(1-rb/2)*np.exp(-rb/2)

def tei6(R, n=1200000, alpha=1.2):
    # importance: mu ~ 1 + Exp(1/alpha), nu,phi uniform; weight includes p(mu) factors
    MU1=1+RNG.exponential(1/alpha,n); NU1=RNG.uniform(-1,1,n); PH1=RNG.uniform(0,2*np.pi,n)
    MU2=1+RNG.exponential(1/alpha,n); NU2=RNG.uniform(-1,1,n); PH2=RNG.uniform(0,2*np.pi,n)
    ra1,rb1,cta1,ctb1=sphp(R,MU1,NU1); ra2,rb2,cta2,ctb2=sphp(R,MU2,NU2)
    jac1=(R**3/8)*(MU1**2-NU1**2); jac2=(R**3/8)*(MU2**2-NU2**2)
    # 1/r12
    cosg=cta1*cta2+np.sqrt(np.maximum(1-cta1**2,0))*np.sqrt(np.maximum(1-cta2**2,0))*np.cos(PH1-PH2)
    r12=np.sqrt(np.maximum(ra1**2+ra2**2-2*ra1*ra2*cosg,1e-12))
    w0=jac1*jac2/r12 / ((alpha*np.exp(-alpha*(MU1-1)))*(alpha*np.exp(-alpha*(MU2-1)))) * (2*2*np.pi)**2
    F1=[ph(R,MU1,NU1,PH1,i) for i in range(1,7)]
    F2=[ph(R,MU2,NU2,PH2,ii) for ii in range(1,7)]
    tab={}
    for i in range(6):
        for j in range(i,6):
            for k in range(6):
                for l in range(k,6):
                    key=tuple(sorted([(i+1,j+1),(k+1,l+1)]))
                    if key in tab: continue
                    tab[key]=float(np.mean(F1[i]*F1[j]*F2[k]*F2[l]*w0))
    return tab

def tei6_single(R, i, j, k, l, n=1200000, alpha=1.2):
    MU1=1+RNG.exponential(1/alpha,n); NU1=RNG.uniform(-1,1,n); PH1=RNG.uniform(0,2*np.pi,n)
    MU2=1+RNG.exponential(1/alpha,n); NU2=RNG.uniform(-1,1,n); PH2=RNG.uniform(0,2*np.pi,n)
    ra1,rb1,cta1,ctb1=sphp(R,MU1,NU1); ra2,rb2,cta2,ctb2=sphp(R,MU2,NU2)
    jac1=(R**3/8)*(MU1**2-NU1**2); jac2=(R**3/8)*(MU2**2-NU2**2)
    cosg=cta1*cta2+np.sqrt(np.maximum(1-cta1**2,0))*np.sqrt(np.maximum(1-cta2**2,0))*np.cos(PH1-PH2)
    r12=np.sqrt(np.maximum(ra1**2+ra2**2-2*ra1*ra2*cosg,1e-12))
    w0=jac1*jac2/r12 / ((alpha*np.exp(-alpha*(MU1-1)))*(alpha*np.exp(-alpha*(MU2-1)))) * (2*2*np.pi)**2
    return float(np.mean(ph(R,MU1,NU1,PH1,i)*ph(R,MU1,NU1,PH1,j)*ph(R,MU2,NU2,PH2,k)*ph(R,MU2,NU2,PH2,l)*w0))

def tei6_chunked(R, n_total=10000000, chunk=1000000):
    acc=None; cnt=0
    while cnt<n_total:
        t=tei6(R, n=min(chunk,n_total-cnt))
        if acc is None:
            acc={k:v*min(chunk,n_total-cnt) for k,v in t.items()}
        else:
            for k,v in t.items(): acc[k]+=v*min(chunk,n_total-cnt)
        cnt+=min(chunk,n_total-cnt)
    return {k:v/n_total for k,v in acc.items()}

if __name__=="__main__":
    R=1.6
    t=tei6(R)
    out={"R":R,
         "(11|11)":round(t[((1,1),(1,1))],4),
         "(11|22)":round(t[((1,1),(2,2))],4),
         "(11|55)":round(t[((1,1),(5,5))],4),
         "(55|55)":round(t[((5,5),(5,5))],4)}
    print(json.dumps(out,indent=2))
    with open("ZeroGPU/results/zb116_tei6d.json","w") as fh: json.dump(out,fh,indent=2)
