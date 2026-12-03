#!/usr/bin/env python3
"""Zb115：H2 的 6 函数（1s+2p+2s）21 构型 FCI。O/V 椭球精确，T 用 3D 网格（梯度解析），tei 用 MC。"""
import json, math
import numpy as np

RNG = np.random.default_rng(53)
C2P = 1/(4*math.sqrt(2*math.pi)); C2S = 1/(2*math.sqrt(2*math.pi))

def phi(R, pts, i):
    x,y,z = pts[:,0],pts[:,1],pts[:,2]
    ra = np.sqrt(x*x+y*y+z*z)+1e-12; rb = np.sqrt(x*x+y*y+(z-R)**2)+1e-12
    if i==1: return np.exp(-ra)/math.sqrt(math.pi)
    if i==2: return np.exp(-rb)/math.sqrt(math.pi)
    if i==3: return C2P*ra*np.exp(-ra/2)*(z/ra)
    if i==4: return C2P*rb*np.exp(-rb/2)*((z-R)/rb)
    if i==5: return C2S*(1-ra/2)*np.exp(-ra/2)
    return C2S*(1-rb/2)*np.exp(-rb/2)

def grad(R, pts, i):
    x,y,z = pts[:,0],pts[:,1],pts[:,2]
    ra = np.sqrt(x*x+y*y+z*z)+1e-12; rb = np.sqrt(x*x+y*y+(z-R)**2)+1e-12
    if i in (1,2):
        rr = ra if i==1 else rb; ex = np.stack([x,y,z]) if i==1 else np.stack([x,y,z-R])
        return -(np.exp(-rr)/math.sqrt(math.pi))*ex/rr
    if i in (3,4):
        rr = ra if i==3 else rb; zz = z if i==3 else z-R
        ct = zz/rr; rho = np.sqrt(x*x+y*y)+1e-12
        er = np.stack([x/rr,y/rr,zz/rr]); eth = np.stack([zz*x/(rr*rho), zz*y/(rr*rho), -rho/rr])
        sinth = np.sqrt(np.maximum(1-ct**2,0))
        C=C2P
        return C*np.exp(-rr/2)*((1-rr/2)*ct)*er - C*np.exp(-rr/2)*sinth*eth
    rr = ra if i==5 else rb
    er = np.stack([x/rr,y/rr,(z if i==5 else z-R)/rr])
    return C2S*np.exp(-rr/2)*(-0.5-0.5*(1-rr/2))*er

def OV(R):
    mu=np.linspace(1,40,3000); nu=np.linspace(-1,1,3000)
    MU,NU=np.meshgrid(mu,nu,indexing='ij')
    ra=(R/2)*(MU+NU); rb=(R/2)*(MU-NU)
    jac=(R**3/8)*(MU**2-NU**2)*2*np.pi
    cta=(MU*NU+1)/(MU+NU+1e-9); ctb=(MU*NU-1)/(MU-NU+1e-9)
    s1=np.exp(-ra)/math.sqrt(math.pi); s2=np.exp(-rb)/math.sqrt(math.pi)
    p1=C2P*ra*np.exp(-ra/2)*cta; p2=C2P*rb*np.exp(-rb/2)*ctb
    d1=C2S*(1-ra/2)*np.exp(-ra/2); d2=C2S*(1-rb/2)*np.exp(-rb/2)
    f=[s1,s2,p1,p2,d1,d2]
    Vp=2/(R*(MU+NU+1e-9))+2/(R*(MU-NU+1e-9))
    dmu=mu[1]-mu[0]; dnu=nu[1]-nu[0]
    O=np.zeros((6,6)); V=np.zeros((6,6))
    for i in range(6):
        for j in range(6):
            O[i,j]=float(np.sum(f[i]*f[j]*jac)*dmu*dnu)
            V[i,j]=-float(np.sum(f[i]*f[j]*Vp*jac)*dmu*dnu)
    # 对称性强制：b 中心对角 = a 中心对角（两中心镜像对称）；非对角同法
    for (ii,jj) in [(1,1),(2,0),(3,3),(5,5),(2,4),(4,2)]:
        pass
    # mirror symmetry: a<->b exchange (O[0,3]=O[1,2], O[0,5]=O[1,4], O[2,5]=O[3,4])
    O[1,1]=O[0,0]; O[3,3]=O[2,2]; O[5,5]=O[4,4]
    O[3,0]=O[0,3]; O[5,0]=O[0,5]; O[5,2]=O[2,5]
    O[1,3]=O[3,1]=O[0,2]; O[1,5]=O[5,1]=O[0,4]
    V[1,1]=V[0,0]; V[3,3]=V[2,2]; V[5,5]=V[4,4]
    V[3,0]=V[0,3]; V[5,0]=V[0,5]; V[5,2]=V[2,5]

    return O,V

def Tgrid(R, n=180, L=14.0):
    xs=np.linspace(-L,L,n); dx=xs[1]-xs[0]
    X,Y,Z=np.meshgrid(xs,xs,xs,indexing='ij')
    pts=np.stack([X.ravel(),Y.ravel(),Z.ravel()],axis=1)
    G=[grad(R,pts,i) for i in range(1,7)]
    T=np.zeros((6,6))
    for i in range(6):
        for j in range(6):
            T[i,j]=0.5*float(np.sum(np.sum(G[i]*G[j],axis=0)))*dx**3
    return T

def tei(R, n=1500000):
    m=RNG.integers(0,6,n)
    r=RNG.gamma(3.0,0.5,n)
    ct=RNG.uniform(-1,1,n); ph=RNG.uniform(0,2*np.pi,n)
    st=np.sqrt(1-ct**2)
    pts=np.stack([r*st*np.cos(ph), r*st*np.sin(ph), r*ct],axis=1)
    pts[(m==1)|(m==3)|(m==5),2]+=R
    def dens(p):
        return sum(phi(R,p,i)**2 for i in range(1,7))/6
    p1=pts; p2=pts.copy(); RNG.shuffle(p2)
    dps=dens(p1)*dens(p2)
    d12=np.linalg.norm(p1-p2,axis=1)+1e-9
    F1=[phi(R,p1,i) for i in range(1,7)]; F2=[phi(R,p2,i) for i in range(1,7)]
    tab={}
    for i in range(6):
        for j in range(i,6):
            for k in range(6):
                for l in range(k,6):
                    key=tuple(sorted([(i+1,j+1),(k+1,l+1)]))
                    if key in tab: continue
                    tab[key]=float(np.mean(F1[i]*F1[j]*F2[k]*F2[l]/dps/d12))
    return tab

CONFIGS=[(i,j) for i in range(1,7) for j in range(i,7)]
def coeff(c):
    i,j=c
    return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
def get(tab,i,j,k,l):
    p=tuple(sorted((i,j))); q=tuple(sorted((k,l)))
    return tab[tuple(sorted([p,q]))]

def ci(O,H,tab,R):
    Ho=np.zeros((21,21)); Oo=np.zeros((21,21))
    for a,ca in enumerate(CONFIGS):
        cA=coeff(ca)
        for b,cb in enumerate(CONFIGS):
            cB=coeff(cb); hh=0.0; oo=0.0
            for (i,j),va in cA.items():
                for (k,l),vb in cB.items():
                    hh+=va*vb*(H[i-1,k-1]*O[j-1,l-1]+H[j-1,l-1]*O[i-1,k-1]+get(tab,i,k,j,l))
                    oo+=va*vb*O[i-1,k-1]*O[j-1,l-1]
            Ho[a,b]=hh+oo/R; Oo[a,b]=oo
    l,U=np.linalg.eigh(Oo); S=U@np.diag(1/np.sqrt(np.maximum(l,1e-12)))@U.T
    w=np.linalg.eigvalsh(S@Ho@S)
    return float(w[0])

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        O,V=OV(R); T=Tgrid(R); H=T+V; tab=tei(R)
        E=ci(O,H,tab,R)
        out[str(R)]={"E_CI":round(E,4),"binding_eV":round(float(E+1)*27.2114,2),
                     "T_2s":round(float(T[4,4]),4),"O_2s":round(float(O[4,4]),4)}
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb115_2s.json","w") as fh:
        json.dump(out,fh,indent=2,ensure_ascii=False)
