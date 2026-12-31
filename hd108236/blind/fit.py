import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
np.set_printoptions(precision=3,suppress=True)
read=lambda a:np.loadtxt(a,delimiter=',',skiprows=1,usecols=(0,1,2))
H,E,P=map(read,['H.csv','E.csv','pfs_published.csv'])
E=E[E[:,2]<10]
t,y,s=np.vstack([H,E,P]).T
t-=2450000
i=np.repeat(range(3),list(map(len,[H,E,P])))
r=np.choose(i,[1*(t>9100),2+(t>9500).astype(int)+(t>10100),5+(t>8800).astype(int)])
for j in np.unique(r):
 m=r==j;print(j,m.sum(),t[m].min(),t[m].max(),y[m].mean(),y[m].std());y[m]-=y[m].mean()
p=np.array([3.795963,6.203449,14.175685,19.590025,29.54115])
T=np.array([8773.2964,8770.90586,8769.79682,8782.46935,8793.2786])
X=-np.sin(2*np.pi*(t[:,None]-T)/p)
D=t[:,None]-t
def cov(a):
 C=np.diag(s*s+a[i]**2)
 if len(a)>3:
  A,L,R,B=a[3:]
  C+=A*A*np.exp(-.5*(D/L)**2-B*np.sin(np.pi*D/R)**2)
 return C
def fit(C,m=i>=0,x=X,groups=r,loss=False):
 Z=np.column_stack([x,(groups[:,None]==np.unique(groups[m]))])[m]
 c=cho_factor(C[np.ix_(m,m)])
 W=cho_solve(c,Z).T; V=np.linalg.inv(W@Z);b=V@W@y[m]
 if loss:
  e=y[m]-Z@b
  return np.log(c[0].diagonal()).sum()+.5*(e@cho_solve(c,e)-np.linalg.slogdet(V)[1])
 return b[:5],np.sqrt(V.diagonal()[:5]),(V@W)[:5]
def opt(m,gp):
 def fun(a):return fit(cov(a),m,loss=True)
 b=[(.05,10)]*3+[(.1,10),(8,150),(15,55),(.1,6)]
 o=min([minimize(fun,[2.,2.,2.]+([3.,45.,R,2.] if gp else []),bounds=b[:7 if gp else 3],method='L-BFGS-B') for R in ([17,22,27,32,38,45,52] if gp else [0])],key=lambda z:z.fun)
 print(o.fun,o.x);return o.x
if __name__=='__main__':
 for m in [i==0,i==1,i==2,i>=0]:
  for gp in [False,True]:
   a=opt(m,gp);print(*fit(cov(a),m)[:2])
 np.save('a.npy',a)
