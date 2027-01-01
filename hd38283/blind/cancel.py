from orbit import *
from scipy.optimize import minimize
b=pd.read_csv('spec.csv');h=b.groupby(b.BJD.astype(int)).mean(numeric_only=True);u=h.BJD.values-2450000
x=np.load('fit5.npy')
for c in ['RV_mlc_nzp','own']:
 Y=h[c].values
 def cost(q):
  p,a,d,j=q
  def res(T,R):return R-rv(x,T)-rv([p,a,d],T)
  r=res(t,y);v=s*s+j*j;r-=np.average(r,weights=1/v)
  return .5*(np.sum(np.log(v)+r*r/v)+25*(1+np.log(np.var(res(u,Y)))))
 base=minimize(lambda j:cost([400,0,0,j[0]]),[4]).fun
 null=base-12.5*np.log(np.var(Y-rv(x,u))/np.var(Y))
 z=min([minimize(cost,[p,0,0,4],bounds=[(300,500),(-25,25),(-25,25),(.1,25)]) for p in np.arange(300,501,5)],key=lambda r:r.fun)
 print(c,z.x,null-z.fun)
