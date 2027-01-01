from orbit import *
from scipy.stats import f
b=pd.read_csv('spec.csv');h=b.groupby(b.BJD.astype(int)).mean(numeric_only=True);u=h.BJD.values-2450000
for c in ['RV_mlc_nzp','own']:
 Y=h[c].values;Y-=Y.mean()
 for e in [0,.41,.57,.8]:
  best=(0,)
  for p in np.arange(350,380.01,.25):
   M=tau*np.arange(360)[:,None]/360 if e else np.array([[0.]])
   D=np.stack([rv([p,1,0,e,M],u),rv([p,0,1,e,M],u)],axis=2);D-=D.mean(axis=1,keepdims=True)
   G=D.transpose(0,2,1)@D;z=np.linalg.solve(G,(D.transpose(0,2,1)@Y)[...,None])[...,0]
   rss=np.sum((Y-(D@z[...,None])[...,0])**2,axis=1)
   th=np.arange(360)*tau/360
   A=np.linalg.cholesky(np.linalg.inv(G))@np.array([np.cos(th),np.sin(th)])
   lim=np.sqrt(np.sum((z[:,:,None]+A*np.sqrt(rss*2*f.ppf(.95,2,22)/22)[:,None,None])**2,axis=1)).max(1)
   best=max(best,(lim.max(),p,lim.argmax()))
  print(c,e,best)
 X=rv(np.load('fit5.npy'),u);r=Y-X;r-=r.mean()
 for lo,hi in [(115,127),(2,2000),(2,300),(430,2000)]:
  w=tau*u/np.geomspace(lo,hi,15000)[:,None]
  D=np.stack([np.cos(w),np.sin(w)],axis=2);D-=D.mean(1,keepdims=True);T=D.transpose(0,2,1)
  a=np.linalg.solve(T@D,(T@r)[...,None]);rss=np.sum((r-(D@a)[...,0])**2,axis=1);i=rss.argmin()
  print('cancel',lo,hi,tau*u[0]/w[i,0],np.linalg.norm(a[i]),-12.5*np.log(rss[i]/(Y@Y)))
