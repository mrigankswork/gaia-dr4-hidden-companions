from fit import *
rng=np.random.default_rng(123)
a=np.load('a.npy')
def loss(x):
 if np.any(x<[0,0,0,.1,8,15,.1]) or np.any(x>[10,10,10,10,150,55,6]):return np.inf
 return fit(cov(x),i>=0,loss=True)+np.log(x[4])+np.log(x[6])
samples=[]
for start in [22,28,39]:
 x=a.copy();x[5]=start;v=loss(x);chain=[];accept=0
 for j in range(3200):
  u=x+rng.normal(size=7)*[.1,.19,.25,.28,2.9,.85,.68]
  w=loss(u)
  if w<v-rng.exponential()*(-1):x=u;v=w;accept+=1
  if j>=800 and j%4==0:
   b,e,_=fit(cov(x));samples.append([b,e]);chain.append(np.r_[x,b])
 print(accept,np.mean(chain,0),np.std(chain,0),flush=True)
b,e=np.array(samples).transpose(1,0,2)
print(b.mean(0),np.sqrt(b.var(0)+(e**2).mean(0)))
k=rng.normal(b,e,(150,*b.shape)).reshape(-1,5)
scale=(rng.normal(.869,.05,(len(k),1)))**(2/3)*(p/365.25)**(1/3)/.08946
for z in [k,k*scale,k*scale*5.514/np.array([1.615,2.071,2.539,3.083,2.017])**3]:
 print(z.mean(0),z.std(0),np.nanpercentile(np.where(k>0,z,np.nan),95,0))
