import numpy as np,os,sys
from scipy.optimize import least_squares,minimize_scalar
from scipy.interpolate import CubicSpline
P=3.6773543;T0=2460716.8531385; V=np.arange(-70,71,dtype=float)
def geo(t,t0=T0,b=.974,k=.0805,a=7.22,u=.34,v=.24,sec=300):
 # midpoints and 7 subdivisions of the exposure. integrate visible disk of the companion
 th=(np.arange(80)+.5)*2*np.pi/80;r=k*np.sqrt((np.arange(40)+.5)/40)[:,None]
 dx=(r*np.cos(th)).ravel();dy=(r*np.sin(th)).ravel()
 ph=(t[:,None]-t0+sec/86400*(np.arange(7)-3)/7)*2*np.pi/P
 x=a*np.sin(ph)[:,:,None]+dx;y=b*np.cos(ph)[:,:,None]+dy
 l=1-x*x-y*y;mu=np.sqrt(np.clip(l,0,1));w=(l>0)*(1-u*(1-mu)-v*(1-mu)**2)
 f=w.mean((1,2))*k**2/(1-u/3-v/6);den=np.maximum(w.sum((1,2)),.01)
 x1=(w*x).sum((1,2))/den;y1=(w*y).sum((1,2))/den
 return f/f.max(),x1,y1
def summed(z,lo=0,hi=33,order=None,fib=slice(None)):
 if order is None:order=np.arange(lo,hi)
 m=z['mapp'][fib][:,order];s=z['sc'][fib][:,order];S=np.nansum(s,axis=(0,1));Q=np.nansum(m,axis=(0,1))/S*1e3
 b=z['base'][order];base=np.nansum(b*np.nansum(s,(0,2)),0)/np.nansum(s,(0,1,2))
 return Q,S,base
def center(base,wing=34):
 c=CubicSpline(V,base);x=np.linspace(0,wing,145)
 return minimize_scalar(lambda p:np.mean((c(p+x)-c(p-x))**2),bounds=(-8,8),method='bounded').x
def fit(Q,S,base,g,mask=None,wing=32,method='all',scale=1.,par=None):
 f,x,y=g; vc=center(base);i=abs(V-vc)<=wing;v=V[i]-vc;bb=base[i]/base.max()
 if mask is None:mask=np.ones(len(f),bool)
 wt=np.sqrt(S[:,i]/np.median(S));wt[~mask]=0
 # scale A B for projected rotation along and perpendicular to the chord, Gaussian width w in km/s
 def model(p):
  A,B,w,h,d,e=p
  mid=A*x+B*y
  Z=np.exp(-.5*((v[None,:]-mid[:,None])/w)**2)
  return (h*Z-d*bb+e)*f[:,None]
 def fun(p):return ((model(p)-Q[:,i])*wt).ravel()
 if par is None:par=[25,0,5,2,.5,0]
 res=least_squares(fun,par,bounds=([-55,-33,2,-5,-4,-3],[55,33,10,6,4,3]))
 p=res.x
 return p,vc,model(p),wt,i
def obs(z,lo=0,hi=33,order=None,fib=slice(None),g=None,wing=32,mask=None):
 if g is None:g=geo(z['t'])
 Q,S,b=summed(z,lo,hi,order,fib);p,vc,M,wt,i=fit(Q,S,b,g,wing=wing,mask=mask)
 A,B,w,h,d,e=p;lam=np.degrees(np.arctan2(-B,A))
 print('band',lo,hi,'vc',np.round([center(b,j) for j in [20,34,50]],3),'A B width height disk const',p.round(3),'lam',round(lam,2),'resid',np.std((M-Q[:,i])*wt).round(3))
 return p
def read(f):return dict(np.load('shadow503'+f+'.npz'))
if __name__=='__main__':
 for ref in ['Sun','G']:
  z=read(ref);g=geo(z['t'])
  for lo,hi in [(0,33),(0,16),(16,33),(35,48),(0,48)]:obs(z,lo,hi,g=g)
  for j in range(3):obs(z,fib=slice(j,j+1),g=g)
  for w in (18,24,40,50):obs(z,wing=w,g=g)
  for a,b,k in [(7.47,.956,.0724),(7.0,.995,.095),(7.22,.974,.0805)]:obs(z,g=geo(z['t'],a=a,b=b,k=k))
