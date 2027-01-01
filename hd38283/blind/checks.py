from orbit import *
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
from scipy.optimize import minimize
iers.conf.auto_download=False
bc=SkyCoord(84.260532,-73.699813,unit='deg').radial_velocity_correction(obstime=Time(t+2450000,format='jd'),location=EarthLocation.from_geodetic(149.066,-31.277,1165)).value
print('BERV',bc.min(),bc.max(),np.corrcoef(y,bc)[0,1],np.polyfit(bc,y,1),np.std(y-np.polyval(np.polyfit(bc,y,1),bc)))
for n in [3,5,6]:
 x=np.load('fit%d.npy'%n)
 print(n,'K',np.hypot(*x[1:3]),'phase',np.degrees(np.arctan2(-x[2],x[1])+tau*(t[0]-3200)/x[0])%360)
 if n==5:print('Tp',3200-x[4]*x[0]/tau-6*x[0],'omega',np.degrees(np.arctan2(-x[2],x[1]))%360)
 if n==6:print(np.hypot(*x[4:]),np.degrees(np.arctan2(-x[5],x[4])+tau*(t[0]-3200)/x[3])%360)
 def cost(q,f):
  a=q[:-1].copy()
  if f:
   a[0]=365.25
   if n==6:a[3]=121.75
  r=y-rv(a,t);v=s*s+q[-1]**2;r-=np.average(r,weights=1/v)
  return .5*np.sum(np.log(v)+r*r/v)
 print('annual delta',np.diff([minimize(cost,[*x,4],args=(f,),method='Nelder-Mead',options={'maxiter':5000}).fun for f in [False,True]]))
b=pd.read_csv('spec.csv')
print('BERV diff',np.std(b.own-b.raw-1000*(b.BERV-b.BERV_DRS)), 'time',max(abs(b.BJD_DRS-b.BJD))*86400)
h=b.groupby(b.BJD.astype(int)).mean(numeric_only=True);u=h.BJD.values-2450000
for c in ['RV_mlc_nzp','own']:
 Y=h[c].values;Y-=Y.mean()
 for e in [0,.41,.57,.8,.9]:
  maxK=0;best=1e6
  for p in np.arange(350,381,1):
   M=tau*np.arange(180)[:,None]/180
   A=rv([p,1,0,e,M],u);B=rv([p,0,1,e,M],u)
   D=np.stack([A,B],axis=2);D-=D.mean(axis=1,keepdims=True)
   G=D.transpose(0,2,1)@D;z=np.linalg.solve(G,(D.transpose(0,2,1)@Y)[...,None])[...,0]
   rss=np.sum((Y-(D@z[...,None])[...,0])**2,axis=1)
   best=min(best,rss.min())
   maxK=max(maxK,np.max(np.linalg.norm(z,axis=1)+np.sqrt(rss*np.expm1(5.991/len(Y))/np.linalg.eigvalsh(G)[:,0])))
  print(c,e,maxK,best)
