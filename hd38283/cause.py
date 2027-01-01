# is the AAT signal tied to where the star stood in the sky, to the Earth's motion, or to the season?
import numpy as np,warnings; warnings.filterwarnings('ignore'); from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.auto_max_age=None
from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation,AltAz; import astropy.units as u
s=SkyCoord(84.260532*u.deg,-73.699813*u.deg); print('ecliptic latitude %.1f deg'%s.barycentrictrueecliptic.lat.deg); AAT=EarthLocation.from_geodetic(149.0661*u.deg,-31.2770*u.deg,1164*u.m)
t,v,e=np.loadtxt('aat_wittenmyer2013.csv',delimiter=',',skiprows=1).T; T=Time(t,format='jd'); alt=s.transform_to(AltAz(obstime=T,location=AAT)).alt.deg; X=1/np.sin(np.radians(alt)); b=s.radial_velocity_correction(obstime=T,location=AAT).to(u.km/u.s).value
ha=((T.sidereal_time('apparent',AAT.lon)-s.ra).wrap_at(180*u.deg)).hour; d=(t-2451544.5)%365.25; print('altitude %.0f to %.0f deg, airmass %.2f to %.2f, barycentric velocity %.1f to %.1f km/s'%(alt.min(),alt.max(),X.min(),X.max(),b.min(),b.max()))
def L(C,j=None):
    A=np.c_[np.ones(len(t)),C] if C is not None else np.ones((len(t),1)); o=-1e9
    for j in np.exp(np.linspace(np.log(.3),np.log(20),60)):
        w=1/(e*e+j*j); q=np.linalg.lstsq(A*w[:,None]**.5,v*w**.5,rcond=None)[0]; l=-.5*np.sum(w*(v-A@q)**2)+.5*np.log(w).sum()
        if l>o: o,r,jj=l,v-A@q,j
    return o,np.std(r),jj,A.shape[1]
c=lambda P,h=1:np.c_[tuple(f(2*np.pi*k*t/P) for k in range(1,h+1) for f in(np.cos,np.sin))]; M={'nothing':None,'airmass':X,'barycentric velocity':b,'hour angle':np.c_[np.sin(ha*np.pi/12),np.cos(ha*np.pi/12)],'year (365.25 d)':c(365.25),'year + half':c(365.25,2),'year + half + third':c(365.25,3),'published 363.2 d':c(363.2),'published 363.2 + 121.3':np.c_[c(363.2),c(121.3)]}
n=len(t); print('%-26s %6s %6s %5s %7s'%('model','lnL','rms','n par','BIC'))
for k,C in M.items(): l,r,j,p=L(C); print('%-26s %6.1f %6.2f %5d %7.1f'%(k,l,r,p+1,-2*l+(p+1)*np.log(n)))
print('correlation with airmass %.2f, barycentric velocity %.2f'%(np.corrcoef(v,X)[0,1],np.corrcoef(v,b)[0,1])); i=np.argsort(d); print('month: mean AAT velocity, airmass, n'); mo=(d//30.44).astype(int); [print(k+1,'%.1f %.2f %d'%(v[mo==k].mean(),X[mo==k].mean(),(mo==k).sum())) for k in range(12) if (mo==k).any()]
yr=(t-2450448)//365.25; h=t<np.median(t)
for a,q in(('first half',h),('second half',~h)): A=np.c_[np.ones(q.sum()),c(363.2)[q]]; w=1/(e[q]**2+25); m=np.linalg.lstsq(A*w[:,None]**.5,v[q]*w**.5,rcond=None)[0]; print(a,'K %.1f at 363.2 d, phase %.0f deg'%(np.hypot(*m[1:]),np.degrees(np.arctan2(m[2],m[1]))))
