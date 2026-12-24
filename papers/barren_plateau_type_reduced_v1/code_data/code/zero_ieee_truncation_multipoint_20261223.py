"""Multi-point validation of local-cone truncation on IEEE 30/57/118 p=2."""
import sys,time,json,numpy as np
sys.path.append('.')
from zero_ieee_powergrid_20261223 import parse_case
from zero_ieee_truncation_20261223 import prepare_trunc
from zero_engine_adjoint_grad_20261222 import prepare,eval_adjoint
rng=np.random.default_rng(20261223)
points=[(float(b1),float(b2),float(g1),float(g2)) for b1,b2,g1,g2 in rng.uniform(0,2*np.pi,(5,4))]
out={}
# IEEE30 exact + truncation
N,edges,_=parse_case('ieee_case30.m')
t0=time.time();prep30=prepare(N,edges,2);print('IEEE30 prepare exact',time.time()-t0,flush=True)
res30=[]
for idx,(b1,b2,g1,g2) in enumerate(points):
 t=time.time();v,g=eval_adjoint(prep30,2,[b1,b2],[g1,g2]);te=time.time()-t
 row={'point':[b1,b2,g1,g2],'exact':float(v),'grad':g.tolist(),'t_exact':te,'K':{}}
 for K in [8,10,12,14,16,18,20]:
  t=time.time();prep=prepare_trunc(N,edges,2,K);tp=time.time()-t
  t=time.time();vv,gg=eval_adjoint(prep,2,[b1,b2],[g1,g2]);tt=time.time()-t
  relv=abs(vv-v)/abs(v); relg=float(np.max(np.abs(gg-np.array(g)))/max(1e-12,np.max(np.abs(g))))
  row['K'][str(K)]={'value':float(vv),'grad':gg.tolist(),'t_prep':tp,'t_eval':tt,'rel_value':relv,'rel_grad_max':relg}
  print('IEEE30 pt',idx,'K',K,'relv',relv,'relg',relg,flush=True)
 res30.append(row)
out['IEEE30']=res30
# IEEE57/118 truncation only
for n,Ks in [(57,[8,10,12,14,16]),(118,[8,10,12,14])]:
 N,edges,_=parse_case(f'ieee_case{n}.m');res=[]
 for idx,(b1,b2,g1,g2) in enumerate(points):
  row={'point':[b1,b2,g1,g2],'K':{}}
  for K in Ks:
   t=time.time();prep=prepare_trunc(N,edges,2,K);tp=time.time()-t
   t=time.time();vv,gg=eval_adjoint(prep,2,[b1,b2],[g1,g2]);tt=time.time()-t
   row['K'][str(K)]={'value':float(vv),'grad':gg.tolist(),'t_prep':tp,'t_eval':tt}
   print(f'IEEE{n} pt',idx,'K',K,'v',vv,flush=True)
  res.append(row)
 out[f'IEEE{n}']=res
json.dump(out,open('ieee_truncation_multipoint_20261223.json','w'),indent=1)
print('SAVED ieee_truncation_multipoint_20261223.json',flush=True)
