from orbit import *
from astropy.io import fits
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
import astropy.units as u,os
from scipy.ndimage import uniform_filter1d
iers.conf.auto_download=False
b=pd.read_csv('bank').sort_values('BJD').reset_index(drop=True)
r=[];F=[]
w=np.arange(430000,550000)/100
for f,mjd in pd.read_csv('allids').sort_values('t_min').values:
 if not os.path.exists(f) or os.stat(f).st_size<5264640:continue
 with fits.open(f) as hd:
  h=hd[0].header;d=hd[1].data[0]
  assert h['SPECSYS']=='BARYCENT' and abs(h['MJD-OBS']-mjd)<1e-6
  a=np.interp(w,d['WAVE'],d['FLUX']);a=np.nan_to_num(a.astype(float))
  F.append(a/np.maximum(1,uniform_filter1d(a,401)))
  r.append([h[k] for k in ['MJD-OBS','EXPTIME','ESO INS DET1 TMMEAN','ESO DRS BERV','ESO DRS BJD','DATE-OBS','OBJECT','ESO TEL TARG ALPHA','ESO TEL TARG DELTA','ESO TEL TARG PMA','ESO TEL TARG PMD']])
print(len(r),set(str(x[6:]) for x in r))
start,exp,frac,berv,jd=np.array([x[:5] for x in r]).T
b=b.iloc[[np.argmin(abs(b.BJD_DRS-j)) for j in jd]].copy()
assert b.index.is_unique
loc=EarthLocation.from_geodetic(*[h['ESO TEL GEO'+k] for k in ['LON','LAT','ELEV']])
tm=Time(start+exp*frac/86400,format='mjd',scale='utc',location=loc)
dt=tm.jyear-2000
star=SkyCoord((84.25840417+dt*.13967/np.cos(np.deg2rad(73.69934))/3600)*u.deg,(-73.69934222-dt*.10704/3600)*u.deg)
bc=star.radial_velocity_correction(obstime=tm).value-1000*berv
light=tm.light_travel_time(star).value
print('start s',max(abs(Time([x[5] for x in r]).mjd-start))*86400)
for name,v in [('UTC',(tm.utc.jd+light-jd)*86400),('TDB',(tm.tdb.jd+light-jd)*86400),('bank',(tm.tdb.jd+light-b.BJD)*86400),('bc',bc),('frac',frac-b.TMMEAN)]:
 print(name,np.percentile(v,[0,50,100]),np.std(v))
F=np.array(F);T=np.median(F,axis=0);g=-np.gradient(T)*100*w/299792458
R=F-T;good=(T>.18)&(T<1.2)&(np.std(R,axis=0)<.04)
print('correlation min',min(np.corrcoef(F[:,good],T[good])[-1,:-1]))
def shift(mask):
 weight=(mask&good)/np.maximum(.3,T)
 return ((np.clip(R,-.05,.05)*g*weight).sum(1)/(weight*g*g).sum())
b['raw']=shift(w>0);b['own']=b.raw+bc;b['split']=shift(w<4800)-shift(w>=4800)
b['diff']=b.own-b.RV_mlc
b['bad']=b.RV_drs<0
print(b.groupby('bad')[['diff','split','raw','RV_mlc']].agg(['mean','std','size']).T)
print('drs',np.std((b.own-b.RV_drs)[~b.bad]),'corr',b.own.corr(b.RV_mlc))
b.to_csv('spec.csv',index=False)
