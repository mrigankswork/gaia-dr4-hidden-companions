exec(open('model.py').read().split("if __name__")[0])
rng=np.random.default_rng(503)
ph=np.load('phot.npz');qt,ct=ph['q'],ph['cov2']
def photgeom(t,q=qt,du=0,sec=300):return geo(t,t0=T0+q[0]/1440,b=q[3],k=q[2],a=q[4],u=.34+du,sec=sec)
def stats(p):return np.r_[p[:2],np.degrees(np.arctan2(-p[1],p[0])),p[2:4]]
def contrast(Q,S,b,g,o,ns=30000):
 # fixed prograde path versus its mirror, not fitted to measured speed
 v=V-center(b);f,x,y=g;G=lambda h:np.exp(-.5*((v[None,:]-h[:,None])/6)**2)
 A=f[:,None]*(G(23*x)-G(-23*x)); A=A-A.mean(0)
 # physical differences in time rows, evaluated over whole velocities
 r=(Q@A.T)
 score=np.trace(r);sig=np.std(r[o],axis=0,ddof=1)
 # empirical variance from out of transit rows as entire vectors
 vals=np.zeros(ns);perm=np.zeros(ns);n=len(Q)
 for i in range(0,ns,1000):
  a=np.arange(n);idx=rng.choice(np.where(o)[0],size=(1000,n))
  vals[i:i+1000]=np.sum(r[idx,a],1)
  shuffle=rng.random((1000,n)).argsort(1);perm[i:i+1000]=np.sum(r[shuffle,a],1)
 # block wild bootstrap on out of transit frames, and two arms of the transit
 print('contrast signed, OOT sigma, permutation p, null span',round(score,2),round(score/vals.std(),2),round((1+np.sum(perm>=score))/(1+len(perm)),6),np.percentile(perm,[.01,99.99]).round(1))
def statset(ref,lo,hi,N=400):
 z=read(ref);t=z['t'];g=photgeom(t);o=z['out'];Q,S,b=summed(z,lo,hi);p,c,M,wt,i=fit(Q,S,b,g)
 print('band',ref,lo,hi,'center',round(c,3),'A B lambda width height',stats(p).round(3))
 contrast(Q,S,b,g,o)
 # bootstrap independent spectral orders including whole CCF and baseline
 D=[];O=[];B=[];L=[];H=[];n=len(t)
 for j in range(N):
  ii=rng.integers(lo,hi,hi-lo)
  qq,ss,bb=summed(z,order=ii)
  D.append(stats(fit(qq,ss,bb,g,par=p)[0]))
  # resample whole out-of-transit residuals including how the OOT mean was measured
  qq=Q.copy();ix=rng.choice(np.where(o)[0],size=n)
  noise=Q[ix]*np.sqrt(S[ix]/S)
  qq[:,i]=M+noise[:,i]-np.average(noise[o][:,i],axis=0,weights=S[o][:,i])
  O.append(stats(fit(qq,S,b,g,par=p)[0]))
  # 3 epoch moving-block residual bootstrap
  ix=(rng.integers(0,n,size=(n//3+1,1))+np.arange(3)[None,:]).ravel()[:n]%n
  noise=(Q[:,i]-M)[ix]*np.sqrt(S[ix][:,i]/S[:,i])
  qq[:,i]=M+noise-np.average(noise[o],axis=0,weights=S[o][:,i])
  B.append(stats(fit(qq,S,b,g,par=p)[0]))
  if j<100:
   gg=photgeom(t,rng.multivariate_normal(qt,ct),rng.normal(0,.08))
   H.append(stats(fit(Q,S,b,gg,par=p)[0]))
 for j in np.where(g[0]>.01)[0]:
  L.append(stats(fit(Q,S,b,g,mask=abs(np.arange(n)-j)>1,par=p)[0]))
 for label,a in [('order',D),('oot',O),('3block',B),('phot',H),('drop3',L)]:
  print(label,'sd',np.std(a,axis=0).round(3),'ci',np.percentile(a,[2.5,97.5],axis=0)[:,:3].round(2).ravel())
 np.savez('bdstat'+ref+str(lo)+'_'+str(hi)+'.npz',p=p,order=D,oot=O,block=B,phot=H,drop=L)
for args in [('G',0,33,600),('Sun',0,33,250),('G',0,16,160),('G',16,33,160),('G',35,48,160),('G',0,48,200)]:statset(*args)
