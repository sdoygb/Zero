#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""k_calibration.py — 理论/锚定并进：K 捷径 vs 逐模公式，V–C 标定与 Ni-W 预言。

两个 lambda 对象：
  (a) K 捷径：lambda/cell = K N_B D_I^2（K=8.18e-3，来自 slab 的 6 模总 lambda）
  (b) 逐模：lambda_1 = 2 N_B g^2 / omega,  g=(D_I/R0) u0,  u0=sqrt(hbar/(2 mu omega))
     —— Ag/GO 的 0.0600 就是 (b) 算的；K 是 (a) 的每胞总量，不是单模。
数据：V–C 1976（Tc ~5.3 K + 10–15% => 需 lambda ~0.46）
"""
import math, json, os
HBAR=1.054571817e-34; AMU=1.66053907e-27; KB_EV=8.617333e-5; MEV=1.0/KB_EV
def lam1(NB, DI, R0, mu_amu, w_K):
    w_ev=w_K*KB_EV
    w_rad=w_ev*1.602176634e-19/HBAR
    u0=math.sqrt(HBAR/(2*mu_amu*AMU*w_rad))*1e10  # A
    g=(DI/R0)*u0
    return 2*NB*g*g/w_ev, g, u0
def tc_mcm(lam,w_K,mu=0.12):
    den=lam-mu*(1+0.62*lam)
    if den<=0: return 0.0
    return (w_K/1.2)*math.exp(-1.04*(1+lam)/den)
K=8.18e-3
systems={
 'V-C':  dict(NB=1.734, DI=10.25, R0=1.99, lam_need=0.46),
 'Ni-W': dict(NB=1.561, DI=8.49,  R0=2.03, lam_need=None),
 'Ag-C': dict(NB=0.1366,DI=8.67,  R0=2.22, lam_need=None),
}
print('system  mu   w_K    g(eV)   u0(A)   lam1(逐模)  K捷径   Tc(M=1)')
rows=[]
for name,s in systems.items():
    for mu in (3.86,10.0):
        for w in (1021,1707,2250):
            l1,g,u0=lam1(s['NB'],s['DI'],s['R0'],mu,w)
            lK=K*s['NB']*s['DI']**2
            rows.append(dict(system=name,mu=mu,w=w,g=g,u0=u0,lam1=l1,lamK=lK,Tc=tc_mcm(l1,w)))
            print('%-5s %5.2f %5d  %.3f  %.4f  %.3f       %.2f   %.0f'%(name,mu,w,g,u0,l1,lK,tc_mcm(l1,w)))
# V-C 拟合：哪个 (mu,w) 的 lam1 最接近 0.46
print('\nV-C fit (target 0.46):')
for r in rows:
    if r['system']=='V-C':
        print('  mu=%.2f w=%d lam1=%.3f  ratio=%.2f'%(r['mu'],r['w'],r['lam1'],r['lam1']/0.46))
# Ni-W 预言（用 V-C 拟合最好的 (mu,w)）
best=[r for r in rows if r['system']=='V-C' and abs(r['lam1']/0.46-1)<0.35]
print('\nNi-W prediction at V-C-fit points:')
for b in best:
    nw=[r for r in rows if r['system']=='Ni-W' and r['mu']==b['mu'] and r['w']==b['w']][0]
    for M in (1,3,6,10):
        lam=M*nw['lam1']
        print('  mu=%.2f w=%d lam1=%.3f M=%d lam=%.2f Tc=%.0f K'%(b['mu'],b['w'],nw['lam1'],M,lam,tc_mcm(lam,b['w'])))
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
json.dump(rows,open(os.path.join(ZERO,'ZeroGPU','results','k_calibration.json'),'w'),ensure_ascii=False,indent=2)
