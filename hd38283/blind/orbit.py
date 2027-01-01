import numpy as np,pandas as pd,re
from scipy.optimize import least_squares
from scipy.special import logsumexp
from astropy.time import Time
rng=np.random.default_rng(38283)
rows=[]
for l in open('../hd38283/papers/iop.txt').readlines()[199:230]:
 if re.match(r'^\d{4}\.',l):
  v=l[:76].replace('−','-').split()
  if v[0]=='3048.08718':v.insert(1,'-0.19')
  rows.extend(np.array(v[:6],float).reshape(2,3))
t,y,s=np.array(sorted(rows,key=lambda a:a[0])).T
assert len(t)==52
tau=2*np.pi
def rv(x,t):
 p,a,b=x[:3];u=tau*(t-3200)/p
 if len(x)==5:
  e,m=x[3:];M=u+m;E=M
  for _ in range(9):E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
  u=np.arctan2(np.sqrt(1-e*e)*np.sin(E),np.cos(E)-e)
  return a*(np.cos(u)+e)+b*np.sin(u)
 return a*np.cos(u)+b*np.sin(u)+(rv(x[3:],t) if len(x)==6 else 0)
def fit(x,t=t,y=y,s=s,fixed=False):
 def res(z):
  a=z.copy()
  if fixed:
   a[0]=365.25
   if len(a)==7:a[3]=121.75
  return (rv(a[:-1],t)+a[-1]-y)/np.hypot(s,3)
 lo=np.full(len(x)+1,-np.inf);hi=-lo
 if len(x)==5:lo[3]=0;hi[3]=.95
 z=least_squares(res,[*x,-4],bounds=(lo,hi),max_nfev=500)
 return z.fun@z.fun,z.x[:-1],np.std(z.fun*np.hypot(s,3))
def posterior(x):
 n=len(x);d=n+2
 def ll(z):
  q=z.T[:,:,None];ok=(abs(q[0]-364)<16)&(q[-1]>0)&(q[-1]<20)
  if n==5:ok&=(q[3]>=0)&(q[3]<.9)
  if n==6:ok&=(abs(q[3]-121)<7)
  with np.errstate(invalid='ignore'):
   v=s*s+q[-1]**2;r=y-rv(q[:-2],t)-q[-2]
   return np.where(ok[:,0],-.5*(np.log(v)+r*r/v).sum(1),-np.inf)
 z=np.array([*x,np.mean(y-rv(x,t)),4])+rng.normal(size=(64,d))*.06
 l=ll(z);out=[]
 for i in range(3200):
  for j in [0,1]:
   a=slice(j,None,2);h=z[1-j::2][rng.integers(32,size=32)];f=(1+rng.random(32))**2/2
   w=h+f[:,None]*(z[a]-h);b=ll(w);k=b-l[a]+(d-1)*np.log(f)>np.log(rng.random(32))
   z[a][k]=w[k];l[a][k]=b[k]
  if i>=1200 and i%10==0:out.extend(z.copy())
 return np.array(out)
if __name__=='__main__':
 for n in [3,5,6]:
  x=min((fit([363,5,5]+([] if n==3 else [.35,m] if n==5 else [121,2,2])) for m in range(7)),key=lambda a:a[0])
  print(n,x,fit(x[1],fixed=True),flush=True)
  z=posterior(x[1]);np.save(str(n),z);np.save('fit'+str(n),x[1])
  print(np.percentile(np.c_[z,np.hypot(z[:,1],z[:,2])],[16,50,84],axis=0),flush=True)
