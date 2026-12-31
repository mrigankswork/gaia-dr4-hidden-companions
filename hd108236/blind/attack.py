from fit import *
from scipy.stats import truncnorm
a=np.load('a.npy');C=cov(a);b,e,W=fit(C)
for m in [t<np.median(t),t>=np.median(t)]+[r!=j for j in range(7)]:
 print(*fit(C,m)[:2])
for R in [18,20,24,26,29,32,40]:
 print(R,*fit(cov(np.r_[a[:5],R,a[-1]]))[:2])
def proj(Z):
 Q=np.linalg.inv(C);U=Q@Z;return Q-U@np.linalg.solve(Z.T@U,U.T)
Z=(r[:,None]==np.unique(r)).astype(float)
Q=proj(np.c_[Z,X])
z=Q@y/np.sqrt(np.maximum(Q.diagonal(),1e-10))
print('extreme',t[abs(z)>3],z[abs(z)>3],*fit(C,abs(z)<3)[:2])
rng=np.random.default_rng(87)
for j in range(5):
 q=proj(np.c_[Z,np.delete(X,j,1)])
 period=p[j]*np.exp(rng.uniform(-.23,.23,4000))
 F=np.sin(2*np.pi*(t[:,None]/period+rng.random(4000)))
 h=(F*(q@F)).sum(0)
 null=y@q@F/np.sqrt(h)
 sel=abs(1/period-1/p[j])>1/150
 print(j,b[j]/e[j],np.mean(abs(null)>=b[j]/e[j]),np.mean(abs(null[sel])>=b[j]/e[j]),np.std(null[sel]))
 h=(F*(Q@F)).sum(0)
 rec=np.sum(F*(Q@(y[:,None]+F)),axis=0)/h
 print('inject',np.percentile(rec,[16,50,84]))
freq=np.arange(1/60,1/2,1/15000)
F=np.exp(2j*np.pi*t[:,None]*freq)
for k in range(6):
 q=proj(Z);u=F.real;v=F.imag
 U=q@u;V=q@v
 l=(u*U).sum(0);h=(v*V).sum(0);g=(v*U).sum(0)
 d=y@U;f=y@V
 power=(d*d*h+f*f*l-2*g*d*f)/(l*h-g*g)
 j=power.argmax();print('peak',1/freq[j],power[j]);Z=np.c_[Z,u[:,j],v[:,j]]
scale=.869**(2/3)*(p/365.25)**(1/3)/.08946
M=b*scale;S=np.hypot(e*scale,M*2/3*.05/.869)
rho=5.514/np.array([1.615,2.071,2.539,3.083,2.017])**3
print(M,S,M*rho,S*rho)
K=truncnorm.rvs(-b/e,np.inf,loc=b,scale=e,size=(100000,5),random_state=rng)
print(np.percentile(K,95,0),np.percentile(K*scale*(rng.normal(.869,.05,(len(K),1))/.869)**(2/3),95,0))
runs=[]
for j in range(7):
 ix=np.where(r==j)[0];ix=ix[np.argsort(t[ix])]
 for run in np.split(ix,np.where(np.diff(t[ix])>10)[0]+1):
  runs.append(fit(C,~np.isin(np.arange(len(t)),run))[0])
print(len(runs),np.min(runs,0),np.max(runs,0))
