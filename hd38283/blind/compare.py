from orbit import *
from scipy.optimize import minimize
from scipy.stats import spearmanr
b=pd.read_csv('spec.csv')
b['uncorrected']=b.RV_mlc
b['corrected']=b.own-b.NZP_mlc
b['drs']=b.RV_drs_nzp.where(~b.bad)
h=b.groupby(b.BJD.astype(int)).mean(numeric_only=True)
u=h.BJD.values-2450000
months=np.array([a[:7] for a in Time(h.BJD.values,format='jd').iso])
def ll(r):
 v=np.maximum(1,r.var(axis=-1))
 return -.5*r.shape[-1]*(np.log(v)+r.var(axis=-1)/v)
def amp(Y,X):
 D=np.column_stack([np.ones(len(Y)),X]);a=np.linalg.lstsq(D,Y,rcond=None)[0];res=Y-D@a
 return np.round(a[1:],3),np.round(np.sqrt(np.linalg.inv(D.T@D).diagonal()[1:]*(res@res)/(len(Y)-len(a))),3)
def score(Y,V):return logsumexp(ll(Y-V))-np.log(len(V))-ll(Y)
def joint(x,Y,split):
 def cost(q):
  z=q[:len(x)];j=q[-1];r=y-rv(z,t);v=s*s+j*j
  r-=np.average(r,weights=1/v)
  pred=rv(z,u)
  if split:pred=pred*q[-2]/np.hypot(*z[1:3])
  return .5*(np.log(v)+r*r/v).sum()-ll(Y-pred)
 bounds=[(350,378),(None,None),(None,None)]+({3:[],5:[(0,.89),(None,None)],6:[(115,127),(None,None),(None,None)]}[len(x)])+([(None,None)] if split else [])+[(.1,20)]
 return min([minimize(cost,[*w,*([1] if split else []),4],bounds=bounds,method='L-BFGS-B') for w in [x,*np.load(str(len(x))+'.npy')[::1800,:-2]]],key=lambda r:r.fun)
print('n',len(h),np.unique(months),'gap',np.diff(np.sort(u%365.25),append=min(u%365.25)+365.25).max())
for n in [5,3,6]:
 x=np.load('fit%d.npy'%n);z=np.load('%d.npy'%n)[:,:-2];V=rv(z.T[:,:,None],u);X=rv(x,u)
 print('model',n,'pred std',np.percentile(V.std(1),[5,50,95]),'range',np.ptp(X))
 for col in ['RV_mlc_nzp','own','uncorrected','corrected','drs','raw']:
  Y=h[col].values;k=np.isfinite(Y)
  print(col,k.sum(),np.std(Y[k]),score(Y[k],V[:,k]),amp(Y[k],X[k]/np.hypot(*x[1:3])))
  if col not in ['RV_mlc_nzp','own']:continue
  print('blocks',[round(float(score(Y[k],V[:,k])),2) for m in np.unique(months) for k in [months!=m]])
  print("season",[round(float(score(Y[k],V[:,k])),2) for m in np.unique([a[5:] for a in months]) for k in [np.array([a[5:]!=m for a in months])]])
  weights=np.exp(ll(Y-V)-logsumexp(ll(Y-V)));print("ESS",1/(weights@weights),"fixed",ll(Y-X)-ll(Y),"Kdraw",np.percentile(((V-V.mean(1,keepdims=True))@Y)/V.var(1)/len(Y)*np.hypot(z[:,1],z[:,2]),[5,50,95]))
  print('power',np.mean([score(Y-Y.mean()+v,V[::4])>0 for v in V[rng.choice(len(V),200)]]))
  print('chunks',[round(float(score(Y,v)),2) for v in np.array_split(V,4)])
  for split in [True,False]:
   a=joint(x,Y,split);print('joint',split,a.fun,a.x)
  if n==6:print('two amp',amp(Y,np.c_[rv(x[:3],u)/8.92,rv(x[3:],u)/4.25]))
  if n!=5:continue
  for c in ['bad','Halpha','NaD1','NaD2','dLW','CRX','NZP_mlc','BERV']:
   print(c,round(float(spearmanr(Y,h[c]).statistic),2),amp(Y,np.c_[X/9.95,h[c]])[0][0])
  w=np.deg2rad(188);Q=rv([361,np.cos(w),-np.sin(w),.474,tau*(3200+158)/361],u)
  print('2020',amp(Y,Q),ll(Y-8.9*Q)-ll(Y))
  best=[];upper=[]
  for p in np.arange(350,381,.25):
   D=np.c_[np.cos(tau*u/p),np.sin(tau*u/p)];D-=D.mean(0);a=np.linalg.lstsq(D,Y,rcond=None)[0]
   rss=np.sum((Y-Y.mean()-D@a)**2);best.append([rss,p,np.linalg.norm(a)])
   upper.append(np.linalg.norm(a)+np.sqrt(rss*np.expm1(5.991/len(Y))/np.linalg.eigvalsh(D.T@D)[0]))
  print('circular',min(best),max(upper))
