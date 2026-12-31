"""Batch 2: velocity of the star in each public ESO spectrum.  python3 batch2/measure.py <folder with the .fits files> [part parts tag]
Same method as code/measure_eso.py: cross-correlation with the G2 line list, Gaussian fit to the dip, error = scatter of five interleaved fifths of the lines. FEROS zero point: the O2 lines of our own atmosphere (6871-6922 A) must stand still.
Does not read any prediction. Skips spectra already measured. Writes batch2/raw_<tag><part>.csv and the curves; combine.py then makes measured.csv."""
import csv,glob,os,sys,warnings; warnings.filterwarnings('ignore'); import numpy as np; from astropy.io import fits; from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation; import astropy.units as u; from scipy.optimize import curve_fit; from scipy.ndimage import median_filter,percentile_filter
D=sys.argv[1]; part,parts=(int(sys.argv[2]),int(sys.argv[3])) if len(sys.argv)>3 else (0,1); C=299792.458; SITE=EarthLocation.from_geodetic(-70.7346*u.deg,-29.2584*u.deg,2347*u.m); T={t['tic']:t for t in csv.DictReader(open('batch2/targets.csv'))}; done={r['file'] for q in glob.glob('batch2/raw_*.csv') for r in csv.DictReader(open(q))}; X=[r for r in csv.DictReader(open('batch2/exposures.csv')) if r['dp_id'] not in done and os.path.exists(f"{D}/{r['dp_id']}.fits")][part::parts]; tag=sys.argv[4] if len(sys.argv)>4 else 'a'
M=np.loadtxt('code/G2.mas'); mc=(M[:,0]+M[:,1])/2; mw=M[:,2]; k=((mc>4200)&(mc<5850))|((mc>6000)&(mc<6270))|((mc>6330)&(mc<6460))|((mc>6600)&(mc<6800)); mc,mw=mc[k],mw[k]; V=np.arange(-200,201,.5)
def flat(w,f):
    st=max(1,int(round(6/np.median(np.diff(w))))//60); c=median_filter(percentile_filter(f[::st],80,size=61),31); c=np.interp(w,w[::st],c); r=f/np.where(c>0,c,np.nan); r[~np.isfinite(r)]=1; return np.clip(r,-.5,1.6)
def lines(w,r):
    h=1.5/C; g=np.gradient(w); cs=np.r_[0,np.cumsum(r*g)]; e=np.r_[w-g/2,w[-1]]; return np.array([(np.interp(mc*(1+v/C)*(1+h),e,cs)-np.interp(mc*(1+v/C)*(1-h),e,cs))/(2*h*mc*(1+v/C)) for v in V])
ccf=lambda A,s=slice(None):(A[:,s]*mw[s]).sum(1)/mw[s].sum()
gauss=lambda v,a,m,s,c,d:c+d*(v-m)-a*np.exp(-.5*((v-m)/s)**2)
def fit(o,near=None):
    z=o-median_filter(o,161); i=int(np.argmin(z if near is None else np.where(abs(V-near)<10,z,9))); m=abs(V-V[i])<25; return curve_fit(gauss,V[m],o[m],[np.median(o[m])-o[i],V[i],5,np.median(o[m]),0],maxfev=4000)[0]
out=[]; cc=[]; tel=[]; g=np.arange(np.log(6871),np.log(6922),1/C)
for r in X:
    h=fits.open(f"{D}/{r['dp_id']}.fits"); H=h[0].header; w,f=[np.asarray(h[1].data[c][0],float) for c in('WAVE','FLUX')]; k=np.isfinite(f)&(w>4150)&(w<6850); o=dict(tic=r['tic'],file=r['dp_id'],instrument=r['instrument'],eso_target=H['OBJECT'],date=H['DATE-OBS'][:19],snr=round(float(H.get('SNR',0)),1))
    A=lines(w[k],flat(w[k],f[k])); a=ccf(A); cc.append(a)
    try:
        p=fit(a); off=(abs(V-p[1])>35)&(abs(V-p[1])<120); q=a[off]-median_filter(a,61)[off]; n=1.4826*np.median(abs(q-np.median(q))); e=np.std([fit(ccf(A,np.arange(j,len(mc),5)),p[1])[1] for j in range(5)],ddof=1)/5**.5
        z=a-gauss(V,*p); s=np.where((abs(V-p[1])>max(12,3*abs(p[2])))&(abs(V-p[1])<120),a-median_filter(a,61),0); j=int(np.argmin(s)); o.update(measured_km_s=round(p[1],3),error_km_s=round(e,3),dip_depth=round(p[0],4),dip_over_noise=round(p[0]/n,1),line_width_km_s=round(abs(p[2]),2),second_dip_fraction=round(-s[j]/p[0],2),second_dip_at=V[j])
    except Exception as x: o.update(measured_km_s='',error_km_s='',dip_depth='',dip_over_noise=0,line_width_km_s='',second_dip_fraction='',second_dip_at='')
    b=H.get('ESO DRS BARYCORR',H.get('ESO DRS BERV')); t=T[r['tic']]; bv=SkyCoord(float(t['ra'])*u.deg,float(t['dec'])*u.deg).radial_velocity_correction('barycentric',obstime=Time(H['MJD-OBS']+H['EXPTIME']/2/86400,format='mjd',location=SITE)).to_value(u.km/u.s); k=(w>6868)&(w<6935); x,y=w[k]/(1+b/C),f[k]; c=np.interp(x,x[::20],percentile_filter(y[::20],90,size=31)); tel.append(np.interp(g,np.log(x),y/np.where(c>0,c,np.nan))); o['bary_header']=round(b,3); o['bary_minus_header']=round(bv-b,4); out.append(o); print(*o.values(),flush=True)
w=csv.DictWriter(open(f'batch2/raw_{tag}{part}.csv','w',newline=''),out[0],lineterminator='\n'); w.writeheader(); w.writerows(out); np.savez_compressed(f'batch2/raw_{tag}{part}.npz',V=V,ccf=np.array(cc),tel=np.array(tel),files=[r['dp_id'] for r in X])
