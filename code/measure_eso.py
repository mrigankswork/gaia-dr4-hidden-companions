"""Measure the star's velocity in each public ESO spectrum. python3 code/measure_eso.py [folder for the spectra]
Downloads the 20 spectra (60 MB) from the ESO archive on first use. Needs numpy, scipy, astropy. Writes data/eso_velocities.csv.
Method: cross-correlation with the public G2 line mask G2.mas (from github.com/rabrahm/ceres), a Gaussian fit to the dip; error = scatter of five interleaved fifths of the lines.
Zero point: the O2 lines of our own atmosphere (6871-6922 A) must stand still; their shift against the average is removed (FEROS spectra of TIC 63940954 only: those of TIC 199735531 are too faint for this)."""
import csv,os,sys,urllib.request; import numpy as np; from astropy.io import fits; from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation; import astropy.units as u; from scipy.optimize import curve_fit; from scipy.ndimage import median_filter,percentile_filter
D=sys.argv[1] if len(sys.argv)>1 else 'spectra'; os.makedirs(D,exist_ok=True); C=299792.458; SITE=EarthLocation.from_geodetic(-70.7346*u.deg,-29.2584*u.deg,2347*u.m); POS=dict(TIC63940954=(36.06607,-19.96845),TIC199735531=(22.51942,-46.75767)); R=list(csv.DictReader(open('data/eso_predictions.csv')))
for r in R:
    p=f'{D}/{r["file"]}.fits'
    for _ in range(4):
        if os.path.exists(p) and os.path.getsize(p)>3e6: break
        urllib.request.urlretrieve('https://dataportal.eso.org/dataPortal/file/'+r['file'],p)
M=np.loadtxt('code/G2.mas'); mc=(M[:,0]+M[:,1])/2; mw=M[:,2]; k=((mc>4200)&(mc<5850))|((mc>6000)&(mc<6270))|((mc>6330)&(mc<6460))|((mc>6600)&(mc<6800)); mc,mw=mc[k],mw[k]; V=np.arange(-80,121,.5)
def flat(w,f):
    st=max(1,int(round(6/np.median(np.diff(w))))//60); c=median_filter(percentile_filter(f[::st],80,size=61),31); r=f/np.where(np.interp(w,w[::st],c)>0,np.interp(w,w[::st],c),np.nan); r[~np.isfinite(r)]=1; return np.clip(r,-.5,1.6)
def ccf(w,r,sel=slice(None)):
    L,W=mc[sel],mw[sel]; h=1.5/C; g=np.gradient(w); cs=np.r_[0,np.cumsum(r*g)]; e=np.r_[w-g/2,w[-1]]; return np.array([((np.interp(L*(1+v/C)*(1+h),e,cs)-np.interp(L*(1+v/C)*(1-h),e,cs))/(2*h*L*(1+v/C))*W).sum()/W.sum() for v in V])
gauss=lambda v,a,m,s,c,d:c+d*(v-m)-a*np.exp(-.5*((v-m)/s)**2)
def fit(o): i=np.argmin(o); m=abs(V-V[i])<25; return curve_fit(gauss,V[m],o[m],[np.median(o)-o[i],V[i],5,np.median(o),0])[0]
out=[]; tel=[]
for r in R:
    h=fits.open(f'{D}/{r["file"]}.fits'); H=h[0].header; w,f=[np.asarray(h[1].data[c][0],float) for c in('WAVE','FLUX')]; k=np.isfinite(f)&(w>4150)&(w<6850); x,y=w[k],flat(w[k],f[k]); p=fit(ccf(x,y)); e=np.std([fit(ccf(x,y,np.arange(j,len(mc),5)))[1] for j in range(5)],ddof=1)/5**.5
    b=H.get('ESO DRS BARYCORR',H.get('ESO DRS BERV')); bv=SkyCoord(*POS[r['target']]*u.deg).radial_velocity_correction('barycentric',obstime=Time(H['MJD-OBS']+H['EXPTIME']/2/86400,format='mjd',location=SITE)).to_value(u.km/u.s)
    k=(w>6868)&(w<6935); x,y=w[k]/(1+b/C),f[k]; tel.append((x,y/np.interp(x,x[::20],percentile_filter(y[::20],90,size=31)))); out.append(dict(target=r['target'],file=r['file'],instrument=H['INSTRUME'],programme=H['PROG_ID'],date=H['DATE-OBS'][:19],bjd_tdb=r['bjd_tdb'],phase=r['phase'],snr=round(float(H['SNR']),1),measured_km_s=round(p[1],3),error_km_s=round(e,3),line_width_km_s=round(abs(p[2]),2),bary=bv-b))
g=np.arange(np.log(6871),np.log(6922),1/C); Y=np.array([np.interp(g,np.log(x),y) for x,y in tel]); F=[i for i,o in enumerate(out) if o['instrument']=='FEROS' and o['target']=='TIC63940954']; sh=np.zeros(len(out))
for _ in range(8):
    A=np.mean([np.interp(g,g-sh[i]/C,Y[i]) for i in F],0); B=np.gradient(A,g)/C
    for i in F: q=np.linalg.lstsq(np.c_[np.ones(len(g)),A-A.mean(),B-B.mean()],np.interp(g,g-sh[i]/C,Y[i]),rcond=None)[0]; sh[i]-=q[2]/q[1]
for i,o in enumerate(out): b=o.pop('bary'); o['zero_point_shift_km_s']=round(b-sh[i],3) if i in F else 0.; o['velocity_km_s']=round(o['measured_km_s']+o['zero_point_shift_km_s'],3); print(o['target'],o['date'][:10],o['measured_km_s'],o['zero_point_shift_km_s'],o['velocity_km_s'],o['error_km_s'])
w=csv.DictWriter(open('data/eso_velocities.csv','w'),out[0]); w.writeheader(); w.writerows(out)
