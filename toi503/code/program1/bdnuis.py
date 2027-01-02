exec(open('bdstats.py').read().split('for args in')[0])
from scipy.linalg import orth
def nuis(Q,S,b,t,g,o,mode='sine',dt=0,du=0,pr=True):
 c=center(b);i=abs(V-c)<32;v=V[i]-c
 f,x,y=g;dg=CubicSpline(V,b)(V[i],1);ddg=CubicSpline(V,b)(V[i],2)
 q=Q[:,i];w=np.sqrt(S[:,i]/np.median(S));dt=(t-T0)*24
 # All fits free the residual global velocity offset, even after centering on OOT
 tv=-np.sin(2*np.pi*dt/24/P) if mode=='sine' else dt
 def cols(tvs,base):return np.stack([(w*(u[:,None]*base)).ravel() for u in tvs],1)
 C=cols([tv,np.ones(len(t))],dg)
 if mode.startswith('frame'):C=cols(np.eye(len(t)),dg)
 if mode.endswith('shape'):C=np.c_[C,cols(np.eye(len(t)),ddg)]
 if mode=='quadratic':C=np.c_[C,cols([dt**2],dg)]
 if mode=='linear-shape':C=np.c_[C,cols([dt,np.ones(len(t))],b[i])]
 pinv=np.linalg.pinv(C)
 def rr(p):
  A,B,sd,h,d,e=p
  z=np.exp(-.5*((v[None,:]-(A*x+B*y)[:,None])/sd)**2)
  return ((q-(h*z-d*b[i]/b.max()+e)*f[:,None])*w).ravel()
 def res(p):
  r=rr(p)
  return r-C@(pinv@r)
 sols=[]
 for a in [-25,0,25]:
  s=least_squares(res,[a,0,6,2.6,.5,0],bounds=([-70,-40,2,0,-6,-4],[70,40,12,8,6,4]))
  sols.append(s)
 s=min(sols,key=lambda u:u.cost);p=s.x
 # nuisance including large CCF shift mode and zero point. standard error by exposure score summed in blocks of 3
 r=s.fun.reshape(q.shape); J=s.jac.reshape((*q.shape,6));score=(J*r[:,:,None]).sum(1)
 H=np.linalg.pinv(s.jac.T@s.jac);U=np.array([score[j:j+3].sum(0) for j in range(0,len(t),3)])
 err=np.sqrt(np.diag(H@U.T@U@H));stat=stats(p);model=(q-rr(p).reshape(q.shape)/w)
 if pr:print(mode,'A B lambda sigma h',stat.round(3),'err',err.round(3),'RV nuisance',np.round((pinv@rr(p))[:3],2),'total SS',round(s.cost,3),'initializations',np.round([[a.x[0],a.cost] for a in sols],2).ravel())
 return p,r/w,model,i
if __name__=='__main__':
 z=read('G');t=z['t'];o=z['out'];g=photgeom(t)
 for lo,hi in [(0,48),(0,33),(35,48)]:
  Q,S,b=summed(z,lo,hi);print(lo,hi)
  for m in ['sine','linear','quadratic','linear-shape','frame','frame-shape']:nuis(Q,S,b,t,g,o,m)
  if lo==0 and hi==48:
   for m in ['sine','frame']:
    p,r,M,i=nuis(Q,S,b,t,g,o,m,pr=False);A=[]
    for j in range(180):
     ix=(rng.integers(0,len(t),size=(len(t)//3+1,1))+np.arange(3)[None,:]).ravel()[:len(t)]%len(t)
     noise=r[ix]*np.sqrt(S[ix][:,i]/S[:,i]);qq=Q.copy();qq[:,i]=M+noise-np.average(noise[o],axis=0,weights=S[o][:,i])
     A.append(stats(nuis(qq,S,b,t,g,o,m,pr=False)[0]))
    print('resampled',m,'sd',np.std(A,axis=0).round(3),'mean',np.mean(A,axis=0).round(3))

