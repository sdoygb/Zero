"""Taylor-model branch-and-bound (second order + global 3rd derivative bound) for torus p=2 f."""
import sys,time,heapq,json,numpy as np
sys.path.append('.')
z=np.load('zero_torus_p2_joint_spectrum_20261223.npz',allow_pickle=True);F=z['F'];M=[int(x) for x in z['M']]
def wrap_modes(Mi):
 a=np.arange(Mi);w=np.where(a<Mi//2,a,a-Mi);w=np.where(w==-(Mi//2),Mi//2,w);return w
modes=[4*wrap_modes(Mi) for Mi in M]
Fm=np.meshgrid(*modes,indexing='ij');mask=np.abs(F)>1e-14;idx=np.where(mask)
k=np.stack([Fm[a][idx] for a in range(4)],axis=1).astype(float);c=F[idx]
pairs=[(a,b) for a in range(4) for b in range(a,4)]
cg=c[:,None]*(1j*k)  # (T,4)
ch=np.stack([-k[:,a]*k[:,b]*c for a,b in pairs],axis=1) # (T,10)
M3=float(np.sum((k**2).sum(axis=1)**1.5*np.abs(c)))
print('terms',len(c),'M3',M3,flush=True)
def eval_center(th):
 # th shape (B,4)
 E=np.exp(1j*(th@k.T))
 f=np.real(E@c);g=np.real(E@cg);H=np.real(E@ch)
 return f,g,H
def upper_bound(th,h):
 f,g,H=eval_center(th)
 B=len(f);h2=(h*h).sum(axis=1)
 lin=(np.abs(g)*h).sum(axis=1)
 # max eigenvalue of symmetric 4x4 H for each box
 Hmat=np.zeros((B,4,4))
 for idxp,(a,b) in enumerate(pairs):
  Hmat[:,a,b]=H[:,idxp];Hmat[:,b,a]=H[:,idxp]
 lmax=np.linalg.eigvalsh(Hmat)[:,-1]
 quad=0.5*np.maximum(0.0,lmax)*h2
 cubic=M3/6.0*(h2**1.5)
 return f,f+lin+quad+cubic+1e-12
class Box:
 __slots__=('lo','hi','upper')
 def __init__(self,lo,hi,upper):self.lo=lo;self.hi=hi;self.upper=upper
 def __lt__(self,o):return self.upper>o.upper
if __name__=='__main__':
 opt=json.load(open('zero_torus_p2_opt_20261223.json'));bx=np.array(opt['best_x']);
 best=float(eval_center(bx[None,:])[0][0]);tol=float(sys.argv[1]) if len(sys.argv)>1 else 1e-4;batch=512
 lo=np.zeros((1,4));hi=np.full((1,4),np.pi/2)
 t=time.time();f,u=upper_bound((lo+hi)/2,(hi-lo)/2)
 print('root upper',float(u[0]),'fcenter',float(f[0]),'time',time.time()-t,flush=True)
 heap=[Box(lo[0],hi[0],float(u[0]))];splits=0;evals=1;t0=time.time();max_leaf=0.0
 while heap:
  if heap[0].upper<=best+tol:
   print('CERTIFIED',heap[0].upper-best,'splits',splits,'evals',evals,'heap',len(heap),'time',time.time()-t0,flush=True);break
  parents=[]
  for _ in range(min(batch,len(heap))):
   b=heapq.heappop(heap)
   if b.upper<=best+tol:
    max_leaf=max(max_leaf,b.upper);continue
   parents.append(b)
  if not parents:continue
  los=[];his=[]
  for b in parents:
   w=b.hi-b.lo;ax=int(np.argmax(w));mid=0.5*(b.lo[ax]+b.hi[ax])
   for side in [0,1]:
    l=b.lo.copy();hh=b.hi.copy()
    if side==0:hh[ax]=mid
    else:l[ax]=mid
    los.append(l);his.append(hh)
  los=np.array(los);his=np.array(his);cent=(los+his)/2
  fc,ub=upper_bound(cent,(his-los)/2);evals+=len(ub);splits+=len(parents)
  # update best from centers (not necessary but helps)
  if len(fc):best=max(best,float(fc.max()))
  for i in range(len(ub)):
   if ub[i]>best+tol:heapq.heappush(heap,Box(los[i],his[i],float(ub[i])))
   else:max_leaf=max(max_leaf,float(ub[i]))
  if splits%20000<batch:
   print('splits',splits,'evals',evals,'heap',len(heap),'gap',heap[0].upper-best if heap else 0,'time',time.time()-t0,flush=True)
  if time.time()-t0>120:
   print('TIMEOUT gap',heap[0].upper-best if heap else None,'splits',splits,'evals',evals,'heap',len(heap),flush=True);break
 else:
  print('CERTIFIED_EMPTY', 'best',best,'tol',tol,'splits',splits,'evals',evals,'time',time.time()-t0,flush=True)
  json.dump({'lower_from_best_point':best,'upper_certified':best+tol,'max_leaf_upper':max_leaf,'tol':tol,'splits':splits,'evals':evals,'time_s':time.time()-t0,'M3':M3,'padding':1e-12,'method':'second-order Taylor upper bound at box centers + global third-derivative bound; all leaf boxes pruned'},open('zero_torus_p2_taylor_cert_20261223.json','w'),indent=1)
