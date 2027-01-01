import numpy as np,pandas as pd,sys
from scipy.optimize import minimize
from scipy.linalg import solve_triangular
from astropy.timeseries import LombScargle
k=sys.argv[1];d=pd.read_csv('../../handoff/blind-'+k+'/velocities.csv')
if k=='C':t,y,e=d.bjd.values-2450000,d.rv_m_s.values,d.err_m_s.values;g=d.set
else:
 d=d[d.drs_qc==True].copy();d['w']=d.rv_err**-2;d['v']=d.rv*d.w;G=d.groupby('date_night');t=G.rjd.mean().values-50000;y=(G.v.sum()/G.w.sum()).values;e=G.w.sum().values**-.5;g=G.instrument_name.first();d=G.mean(numeric_only=True)
X=pd.get_dummies(g).values.astype(float);y-=y.mean();n=len(y);rng=np.random.default_rng(121);print(n,g.value_counts())
def scan(X,y):
 Q=np.linalg.qr(X)[0];r=y-Q@(Q.T@y);ls=LombScargle(t,r);f,p=ls.autopower(minimum_frequency=1/400,maximum_frequency=1/1.1,samples_per_peak=8)
 ix=[]
 for j in np.argsort(-p):
  if all(abs(f[j]-f[l])*np.ptp(t)>1 for l in ix):ix.append(j)
  if len(ix)==5:break
 print('scan',[(round(float(1/f[j]),5),round(float(p[j]),3)) for j in ix])
 count=0
 for j in range(1000):
  u=r.copy()
  for a in X.T[:len(set(g))]:u[a>0]=rng.permutation(r[a>0])
  u-=Q@(Q.T@u)
  count+=LombScargle(t,u).power(f,method='fast').max()>=p.max()
 print('fap',(1+count)/1001);return 1/f[ix[0]]
P=scan(X,y)
def wave(P):return np.c_[np.cos(2*np.pi*t/P),np.sin(2*np.pi*t/P)]
if k=='A':
 periods=np.array([4.040295,9.573083,47.42489]);W=-np.sin(2*np.pi*(t[:,None]-[8385.7321,9161.60861,9136.5372])/periods);scale=1.098**(2/3)*(periods/365.25)**(1/3)/.08946
else:W=wave(P);scale=1
def fit(X,W,y,mode=0,mask=None):
 if mask is None:mask=np.ones(n,bool)
 A=np.c_[X,W][mask];u=y[mask];dt=np.abs(t[mask,None]-t[mask]);b=[(-5,5)]
 if mode:b+=[(-5,5),(0,6)]
 if mode==2:b+=[(np.log(8),np.log(120))]
 def obj(x,show=False):
  z=np.exp(x);C=np.diag(e[mask]**2+z[0]**2)
  if mode:C+=z[1]**2*np.exp(-dt/z[2]-(2*np.sin(np.pi*dt/z[3])**2 if mode==2 else 0))
  L=np.linalg.cholesky(C);M=solve_triangular(L,A,lower=True);v=solve_triangular(L,u,lower=True);H=np.linalg.pinv(M);q=H@v;r=v-M@q
  if show:return q[-W.shape[1]:],np.linalg.norm(H,axis=1)[-W.shape[1]:],H[-W.shape[1]:],L
  return r@r+2*np.log(np.diag(L)).sum()
 z=min([minimize(obj,[0,1,3,np.log(p)][:len(b)],bounds=b) for p in ([12,25,40,65,90] if mode==2 else [25])],key=lambda x:x.fun)
 q,s,H,L=obj(z.x,True);print('fit',mode,round(z.fun+A.shape[1]*np.log(len(u))+len(b)*np.log(len(u)),2),np.exp(z.x).round(2),q.round(3),s.round(3),'scaled',(q*scale).round(2),(s*scale).round(2),'K',round(np.linalg.norm(q),3))
 return q,s,H,L
for m in range(3):
 q,s,H,L=fit(X,W,y,m)
 if k=='C':fit(X,W[:,:0],y,m)
 if k=='A':
  u=H@(rng.normal(size=(n,2000))+solve_triangular(L,W@np.array([1.,2.,2.]),lower=True)[:,None]);print('inject',u.mean(1),u.std(1))
for mask in [t<np.median(t),t>=np.median(t)]:fit(X,W,y,mask=mask)
if k=='A':
 for col in ['ccf_fwhm','ccf_bispan','spectro_smw']:
  a=d[col].values;fit(np.c_[X,a],W,y,mask=np.isfinite(a))
else:
 for j in set(g):
  mask=np.array(g==j)
  if mask.sum()>=5:print(j);fit(X,W,y,mask=mask)
 for col in (['line_width_m_s','contrast','bisector_m_s','s_index'] if k=='C' else ['ccf_fwhm','ccf_bispan','spectro_smw','spectro_halpha']):
  a=d[col].values;mask=np.isfinite(a);Q=np.linalg.svd(X[mask],full_matrices=False);Q=Q[0][:,Q[1]>1e-6];proj=lambda u:u-Q@(Q.T@u);r=proj(a[mask]);print(col,'corr',np.corrcoef(r,proj(y[mask]))[0,1],'power',[(p,LombScargle(t[mask],r).power(1/p)) for p in [P/2,P,2*P]])
 scan(np.c_[X,W],y)
