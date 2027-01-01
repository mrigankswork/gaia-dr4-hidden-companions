exec(open('prep.py').read().split('for h in')[0])
import zlib,sys
from scipy.optimize import brentq
from functools import lru_cache
sizes=b.target.value_counts();names={h.strip():max(set(a.strip().split(','))-{'HD148427B','HD125612B','HD196068'},key=sizes.get) for h,_,a in (l.split('|') for l in open('names'))}
B={k:a for k,a in b.groupby('target')};D=D.reset_index();first=p.dropna(subset=['pl_orbper','pl_rvamp']).sort_values('pl_pubdate',kind='stable').drop_duplicates('pl_name').set_index('pl_name')
def orbit(r):
 def err(k,d):
  a=[abs(r[k+i]) for i in ['err1','err2'] if pd.notna(r[k+i]) and r[k+i]!=0];return max(a,default=d)
 P=r.pl_orbper;K=r.pl_rvamp
 return (P,K,np.nan_to_num(r.pl_orbeccen),np.radians(np.nan_to_num(r.pl_orblper)),err('pl_orbper',0)/P**2,err('pl_rvamp',K*.1))
@lru_cache(None)
def data(n,mode='new'):
 r=s.loc[s.pl==n].iloc[0];a=B[names[r.host]];cut=(pd.Timestamp(r.pub)+pd.offsets.MonthBegin()).to_julian_date()
 a=a[(a.BJD<cut) if mode=='old' else (a.BJD>=cut)]
 for col in ['mlc','drs']:
  v=a['RV_'+col+'_nzp'];u=a['e_RV_'+col+'_nzp'];q=(v.abs()<99999)&(u>0)&(u<99999)
  if col=='drs' or (mode!='drs' and q.mean()>=.5):break
 w=1/u[q]**2;t=a.BJD[q];d=pd.DataFrame(dict(t=t*w,y=v[q]*w,w=w)).groupby(np.floor(t-.7)).sum()
 t=(d.t/d.w).values;y=(d.y/d.w).values;u=1/np.sqrt(d.w.values);block=np.digitize(t,[2457163,2458930]);ok=np.bincount(block)[block]>=4
 t,y,u,block=[x[ok] for x in [t,y,u,block]];span=np.ptp(t) if len(t) else 0;t=t-t.mean() if len(t) else t
 X=[(block==i)*1. for i in np.unique(block)]+[t/max(span,1)];freq=[];long=False
 for _,o in D[(D.hostname==r.host)&(D.pl_name!=n)].dropna(subset=['pl_orbper']).iterrows():
  f=1/o.pl_orbper;freq.append(f)
  if o.pl_orbper>span:long=True;continue
  for j in range(1,2+int(o.pl_orbeccen>.2)):X.extend([np.sin(2*np.pi*j*f*t),np.cos(2*np.pi*j*f*t)])
 if long:X.append((t/max(span,1))**2)
 return t,y,u,np.array(X).T,span,freq,col
def wave(t,f,o,rng):
 P,K,e,w,_,dk=o;M=2*np.pi*(f[:,None]*t+rng.random((len(f),1)));E=M.copy()
 for j in range(14):E-=np.clip((E-e*np.sin(E)-M)/(1-e*np.cos(E)),-1,1)
 return np.maximum(0,rng.normal(K,dk,(len(f),1)))*((1-e*e)*np.cos(E)*np.cos(w)-np.sqrt(1-e*e)*np.sin(E)*np.sin(w))/(1-e*np.cos(E))
def test(n,o,mode='new',fake=0,omit=None):
 t,y,u,X,L,others,col=data(n,mode);P,K,e,w,sf,dk=o
 if omit is not None:
  q=np.floor((t-t.min())/365.25)!=omit;t,y,u,X=t[q],y[q],u[q],X[q];L=np.ptp(t) if len(t) else 0;X=X[:,np.any(X!=0,axis=0)]
 m=2+2*int(e>.2);df=len(t)-X.shape[1]-m
 ret=dict(n_new=len(t),span=L,P=P,K_pub=K,verdict='UNTESTABLE',note=col)
 if len(t)<12 or L<P or df<6 or not np.isfinite(K+P):ret['note']+=' eligibility or missing K/P';return ret
 rng=np.random.default_rng(zlib.crc32((n+str(fake)).encode()));f=1/P
 def draw(f,N):
  z=[]
  for j in range(60):
   a=f*2**rng.uniform(-1,1,5000);q=np.ones(len(a),bool)
   for v in [f]+others:q&=abs(a-v)>1/L
   z.extend(a[q])
   if len(z)>=N:return np.array(z[:N])
  return None
 def design(a):
  z=2*np.pi*a[:,None]*t;h=np.sin(z);c=np.cos(z)
  return np.stack([h,c]+([2*h*c,c*c-h*h] if m==4 else []),axis=1)
 Z=np.c_[X,design(np.array([f]))[0].T]
 def chi(j):
  wt=1/np.hypot(u,j);r=(y-Z@np.linalg.lstsq(Z*wt[:,None],y*wt,rcond=None)[0])*wt;return r@r-df
 jitter=brentq(chi,0,max(np.std(y)*10,1e6)) if chi(0)>0 else 0
 wt=1/np.hypot(u,jitter);Q=np.linalg.svd(X*wt[:,None],full_matrices=False);Q=Q[0][:,Q[1]>Q[1][0]*1e-11]
 width=max(3*sf,.5/L);offset=np.linspace(-width,width,9)
 def scan(fs,Y,inj=None,actual=None):
  delta=np.full(len(fs),-np.inf)
  val=np.full(len(fs),-1.);coef=np.zeros((len(fs),m));best=fs.copy()
  for j,d in enumerate(offset):
   T=design(fs+d)*wt;U=T@Q;G=T@T.transpose(0,2,1)-U@U.transpose(0,2,1)
   try:C=np.linalg.inv(G)
   except np.linalg.LinAlgError:C=np.linalg.pinv(G)
   if j==4:se=np.sqrt(np.maximum(0,(C[:,0,0]+C[:,1,1])/2))
   H=T@Y
   if inj is not None:H=np.stack([H,H+np.einsum('ijk,ik->ij',T,inj)],axis=2)
   V=C@H[...,None] if inj is None else C@H
   h=T@actual if actual is not None else H
   drop=np.einsum("ij,ijk,ik->i",h,C,h);delta=np.maximum(delta,np.where(fs+d>0,drop,-np.inf))
   A=np.hypot(V[:,0],V[:,1]);A[fs+d<=0]=-1
   if j==0:peak=A.copy()
   else:peak=np.maximum(peak,A)
   if inj is None:
    q=A[:,0]>val;coef[q]=V[q,:,0];best[q]=fs[q]+d;val[q]=A[q,0]
  return peak,se,coef,best,delta
 def project(y):
  z=y*wt;return z-(z@Q)@Q.T
 def observe(f,y):
  a,se,c,best,delta=scan(np.array([f]),project(y));return a[0,0],se[0],y-c[0]@design(best)[0],best[0],delta[0]
 A,se,res,best,delta=observe(f,y)
 if fake:
  a=draw(f,1)
  if a is None or a[0]*L<1:return None
  f=a[0];y=res+(wave(t,a,o,rng)[0] if fake>0 else 0);A,se,res,best,delta=observe(f,y)
 fs=draw(f,2000)
 if fs is None:ret.update(verdict='UNDECIDED',note=col+' no trial band');return ret
 H,S,_,_,drops=scan(fs,project(res),project(wave(t,fs,o,rng)),project(y));p0=np.mean(drops>=delta);p1=np.mean(H[:,1]<=A);ratio=se/np.median(S)
 verdict='UNDECIDED'
 if ratio<=1.5:
  if p0<=.001:verdict='CHANGED' if p1<=.001 else 'PERSISTS'
  elif p1<=.001 and p0>.01:verdict='FADED'
 power=np.median(H[:,1])>np.quantile(H[:,0],.95)
 if not power and verdict in ["FADED","CHANGED"]:verdict="UNDECIDED"
 ret.update(power=power,delta=delta,A=A,formal=se,p0=p0,p1=p1,ratio=ratio,peakP=1/best,jitter=jitter,verdict=verdict,note=col+(' bad sampling' if ratio>1.5 else '')+(' wide' if width*L>1 else ''));return ret
def pair(n,mode='new',omit=None):
 o=orbit(D[D.pl_name==n].iloc[0]);a=orbit(first.loc[n]) if n in first.index else o
 x=test(n,a,mode,omit=omit);y=test(n,o,mode,omit=omit) if a!=o else x
 v=[x['verdict'],y['verdict']];z='PERSISTS' if 'PERSISTS' in v else 'FADED' if v==['FADED']*2 else 'CHANGED' if 'CHANGED' in v else 'UNTESTABLE' if v==['UNTESTABLE']*2 else 'UNDECIDED'
 return dict(pl_name=n,hostname=s.loc[s.pl==n,'host'].iloc[0],**{k:x[k] for k in ['n_new','span']},**{k+'_'+l:w for l,r in [('first',x),('default',y)] for k,w in r.items() if k not in ['n_new','span']},verdict=z,note=x['note']+' / '+y['note'])
if __name__=='__main__':
 if sys.argv[1]=='control':
  pos=pd.DataFrame([pair(n) for n in s[(s.K>50)&(s.P<100)].pl]);pos.to_csv('positive.csv',index=False);print(pos[['pl_name','verdict','note']],flush=True)
  rng=np.random.default_rng(7832);out=[]
  for j in range(1,201):
   while True:
    n=rng.choice(s.pl.values)
    if n not in first.index:continue
    o=orbit(first.loc[n]);x=test(n,o,fake=-j-500)
    if x is None or 'p0' not in x:continue
    y=test(n,o,fake=j+500)
    if y is None or 'p0' not in y:continue
    out.append((n,j,x['verdict'],y['verdict']));break
   if j%20==0:print(j,flush=True);pd.DataFrame(out,columns=['name','seed','negative','injected']).to_csv('fake.csv',index=False)
 else:
  out=pd.DataFrame([pair(n) for n in s.pl]);out.to_csv('verdicts.csv',index=False);print(out.verdict.value_counts())
