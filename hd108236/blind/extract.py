import numpy as np,glob,csv
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import EarthLocation,SkyCoord
from astropy.utils import iers
iers.conf.auto_download=False
from scipy.ndimage import gaussian_filter1d
with open('E.csv','w') as out:
 w=csv.writer(out);w.writerow('bjd rv err width bis contrast mask ut file'.split())
 for a in sorted(glob.glob('espresso_ccf/*fits')):
  h=fits.getheader(a);w.writerow([h['ESO QC BJD']]+[1000*h['ESO QC CCF '+k] for k in ['RV','RV ERROR','FWHM','BIS SPAN']]+[h['ESO QC CCF '+k] for k in ['CONTRAST','MASK']]+[h['TELESCOP'],a])
files=sorted(glob.glob('harps_spectra/*fits'))
F=[];T=[];ha=[]
for a in files:
 with fits.open(a) as h:
  d=h[1].data;x=d['WAVE'][0];y=d['FLUX'][0];j=np.searchsorted(x,4100-0.004)
  assert abs(x[j]-4100)<.001
  F.append(y[j:j+220000].copy());T.append(h[0].header['MJD-OBS']+h[0].header['EXPTIME']/172800)
  band=lambda c,b:np.mean(y[abs(x-c)<b])
  ha.append(2*band(6563.17,.8)/(band(6551,4)+band(6581,4)))
t=Time(T,format='mjd',scale='utc',location=EarthLocation.from_geodetic(-70.7346,-29.2584,2400))
bjd=(t.tdb+t.light_travel_time(SkyCoord(186.5740627,-51.3630519,unit='deg'))).jd
f=np.nan_to_num(np.array(F,dtype=float)).reshape(len(T),-1,500)
f/=np.maximum(f.mean(2,keepdims=True),1)
z=np.arange(500)/500-.5
m=gaussian_filter1d(np.median(f,0),.85,axis=1)
x=4100+.01*np.arange(m.size).reshape(m.shape)
g=-np.gradient(m,.01,axis=1)*x/299792458
A=np.stack([m,m*z,np.ones_like(m)],2)
g-= (A@(np.linalg.pinv(A)@g[:,:,None]))[:,:,0]
r=f-m
s=np.median(abs(r),2,keepdims=True)*1.483
q=np.where(abs(r)<6*s,r,0)
v=(q*g).sum(2)/np.maximum((g*g).sum(1),1e-30)
v-=np.median(v,0)
u=np.maximum(1,1.483*np.median(abs(v),0));u[u==1]=1e10
l=x[:,0]
W=((l<5850)|((l>=5980)&(l<6250)))/u**2
for i in range(3):
 w=W*(abs(v)<4*u[:,None].T*np.maximum(1,1.48*np.median(abs(v/u),1)[:,None]))
 w/=w.sum(1)[:,None]
 rv=(w*v).sum(1)
err=np.sqrt(((w*(v-rv[:,None]))**2).sum(1))
with open('H.csv','w') as out:
 w=csv.writer(out);w.writerow(['bjd','rv','err','ha','file']);w.writerows(zip(bjd,rv,err,ha,files))
print(np.percentile([rv,err,ha],[0,10,50,90,100],axis=1))
