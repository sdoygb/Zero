#!/usr/bin/env python3
"""Zb130：6 函数两中心重叠的解析闭式（椭球，不完全 Gamma）。"""
import json, math, sys
import numpy as np

C2P=1/(4*math.sqrt(2*math.pi)); C2S=1/(2*math.sqrt(2*math.pi))
ROOTPI=math.sqrt(math.pi)

def E(k,a):
    """int_1^inf mu^k e^{-a mu} dmu, a>0."""
    if k==0: return math.exp(-a)/a
    return math.exp(-a)/a + (k/a)*E(k-1,a)

def F(k,b):
    """int_{-1}^{1} nu^k e^{-b nu} dnu (b real). G(k,c)=(-1)^k v(c)."""
    c=abs(b)
    if c<1e-10:
        return 0.0 if k%2==1 else 2.0/(k+1)
    sh=math.sinh(c); ch=math.cosh(c)
    if k==0: v=2*sh/c
    elif k==1: v=2*(c*ch-sh)/(c*c)
    elif k==2: v=2*(c*c*sh-2*c*ch+2*sh)/(c**3)
    elif k==3: v=2*(c**3*ch-3*c*c*sh+6*c*ch-6*sh)/(c**4)
    elif k==4: v=2*(c**4*sh-4*c**3*ch+12*c*c*sh-24*c*ch+24*sh)/(c**5)
    else: raise ValueError(k)
    if b>=0: return ((-1)**k)*v
    return v

def poly_mul(p,q):
    out={}
    for (i,j),a in p.items():
        for (k,l),b in q.items():
            out[(i+k,j+l)]=out.get((i+k,j+l),0.0)+a*b
    return out

def poly_add(p,q):
    out=dict(p)
    for k,v in q.items(): out[k]=out.get(k,0.0)+v
    return out

def poly_scale(p,s):
    return {k:v*s for k,v in p.items()}

def atom_func(R, center, kind):
    """returns (A, poly dict {(mu_power,nu_power):coef}, a, b)."""
    if center=='a':
        if kind=='1s':
            return 1/ROOTPI, {(0,0):1.0}, R/2, R/2
        if kind=='2p':
            return C2P, {(1,1):R/2,(0,0):R/2}, R/4, R/4
        if kind=='2s':
            return C2S, {(0,0):1.0,(1,0):-R/4,(0,1):-R/4}, R/4, R/4
    else:
        if kind=='1s':
            return 1/ROOTPI, {(0,0):1.0}, R/2, -R/2
        if kind=='2p':
            return C2P, {(1,1):R/2,(0,0):-R/2}, R/4, -R/4
        if kind=='2s':
            return C2S, {(0,0):1.0,(1,0):-R/4,(0,1):R/4}, R/4, -R/4
    raise ValueError

def overlap(R, c1,k1, c2,k2):
    A1,P1,a1,b1=atom_func(R,c1,k1)
    A2,P2,a2,b2=atom_func(R,c2,k2)
    P=poly_mul(P1,P2)
    a=a1+a2; b=b1+b2
    # (mu^2 - nu^2) * P
    tot=0.0
    for (i,j),c in P.items():
        tot += c*(E(i+2,a)*F(j,b) - E(i,a)*F(j+2,b))
    return A1*A2*(math.pi*R**3/4)*tot

if __name__=="__main__":
    R=1.6
    print("O(1s_a,1s_b)",round(overlap(R,'a','1s','b','1s'),4),"closed",round(math.exp(-R)*(1+R+R*R/3),4))
    print("O(1s_a,2p_b)",round(overlap(R,'a','1s','b','2p'),4))
    print("O(2p_a,1s_b)",round(overlap(R,'a','2p','b','1s'),4))
    print("O(1s_a,2s_b)",round(overlap(R,'a','1s','b','2s'),4))
    print("O(2s_a,1s_b)",round(overlap(R,'a','2s','b','1s'),4))
    print("O(2p_a,2p_b)",round(overlap(R,'a','2p','b','2p'),4))
    print("O(2p_a,2s_b)",round(overlap(R,'a','2p','b','2s'),4))
    print("O(2s_a,2p_b)",round(overlap(R,'a','2s','b','2p'),4))
    print("O(2s_a,2s_b)",round(overlap(R,'a','2s','b','2s'),4))
