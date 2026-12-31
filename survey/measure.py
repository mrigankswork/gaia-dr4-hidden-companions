"""Velocity, line width and line asymmetry of the star in each public ESO spectrum.   python3 survey/measure.py <folder with .fits files> <exposures.csv> <targets.csv> <out> [part parts]
The method of batch2/measure.py (cross-correlation with the G2 line list, Gaussian fit, FEROS zero point later from O2 lines), with 4 more digits, a finer grid near the dip and the bisector span. Reads no prediction and no orbit. Skips spectra already in <out>*.csv."""
import csv,glob,os,sys,warnings; warnings.filterwarnings('ignore'); import numpy as np; from astropy.io import fits; from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation; import astropy.units as u; from scipy.optimize import curve_fit; from scipy.interpolate import CubicSpline; from scipy.ndimage import median_filter,percentile_filter
D,XP,TP,OUT=sys.argv[1:5]; part,parts=(int(sys.argv[5]),int(sys.argv[6])) if len(sys.argv)>6 else (0,1); C=299792.458; SITE=EarthLocation.from_geodetic(-70.7346*u.deg,-29.2584*u.deg,2347*u.m); T={t['tic']:t for t in csv.DictReader(open(TP))}
done={r['file'] for q in glob.glob(OUT+'[0-9]*_*.csv') for r in csv.DictReader(open(q))}; X=[r for r in csv.DictReader(open(XP)) if r['dp_id'] not in done and r['tic'] in T and os.path.exists(f"{D}/{r['dp_id']}.fits")][part::parts]
M=np.loadtxt('code/G2.mas'); mc=(M[:,0]+M[:,1])/2; mw=M[:,2]; k=((mc>4200)&(mc<5850))|((mc>6000)&(mc<6270))|((mc>6330)&(mc<6460))|((mc>6600)&(mc<6800)); mc,mw=mc[k],mw[k]; V=np.arange(-200,201,.5)
def flat(w,f):
    st=max(1,int(round(6/np.median(np.diff(w))))//60); c=median_filter(percentile_filter(f[::st],80,size=61),31); c=np.interp(w,w[::st],c); r=f/np.where(c>0,c,np.nan); r[~np.isfinite(r)]=1; return np.clip(r,-.5,1.6)
def lines(w,r,V):
    h=1.5/C; g=np.gradient(w); cs=np.r_[0,np.cumsum(r*g)]; e=np.r_[w-g/2,w[-1]]; return np.array([(np.interp(mc*(1+v/C)*(1+h),e,cs)-np.interp(mc*(1+v/C)*(1-h),e,cs))/(2*h*mc*(1+v/C)) for v in V])
ccf=lambda A,s=slice(None):(A[:,s]*mw[s]).sum(1)/mw[s].sum()
gauss=lambda v,a,m,s,c,d:c+d*(v-m)-a*np.exp(-.5*((v-m)/s)**2)
def fit(V,o,near=None):
    z=o-median_filter(o,161) if near is None else o; i=int(np.argmin(z)) if near is None else int(np.argmin(abs(V-near))); m=abs(V-V[i])<25; return curve_fit(gauss,V[m],o[m],[np.median(o[m])-o[i],V[i],5,np.median(o[m]),0],maxfev=4000)[0]
def bisector(V,o,p):
    x=np.linspace(p[1]-20,p[1]+20,8001); y=1-CubicSpline(V,o)(x)/(p[3]+p[4]*(x-p[1])); i=int(np.argmax(np.where(abs(x-p[1])<4,y,-9))); f=lambda h:(x[i-np.argmax(y[i::-1]<h*y[i])]+x[i+np.argmax(y[i:]<h*y[i])])/2; return np.mean([f(h) for h in np.linspace(.15,.4,11)])-np.mean([f(h) for h in np.linspace(.6,.88,11)])
out=[]; tel=[]; cc=[]; g=np.arange(np.log(6871),np.log(6922),1/C); fo=None
for r in X:
    try: h=fits.open(f"{D}/{r['dp_id']}.fits"); H=h[0].header; w,f=[np.asarray(h[1].data[c][0],float) for c in('WAVE','FLUX')]
    except Exception as x: print('unreadable',r['dp_id'],x,flush=True); continue
    mid=Time(H['MJD-OBS']+H['EXPTIME']/2/86400,format='mjd',scale='utc',location=SITE); t=T[r['tic']]; S=SkyCoord(float(t['ra'])*u.deg,float(t['dec'])*u.deg); o=dict(tic=r['tic'],file=r['dp_id'],instrument=r['instrument'],eso_target=H['OBJECT'],bjd_tdb='%.6f'%(mid.tdb+mid.light_travel_time(S)).jd,snr=round(float(H.get('SNR',0)),1),velocity_raw='',error='',dip_depth='',dip_over_noise=0,line_width='',bisector='',second_dip_fraction='',second_dip_at='',fifths='')
    k=np.isfinite(f)&(w>4150)&(w<6850); fl=flat(w[k],f[k]); A=lines(w[k],fl,V); a=ccf(A); cc.append(a.astype('f4'))
    try:
        p=fit(V,a); off=(abs(V-p[1])>35)&(abs(V-p[1])<120); q=a[off]-median_filter(a,61)[off]; n=1.4826*np.median(abs(q-np.median(q))); v=np.arange(round(p[1])-30,round(p[1])+30.1,.25); B=lines(w[k],fl,v); b=ccf(B); pf=fit(v,b,p[1]); F5=[fit(v,ccf(B,np.arange(j,len(mc),5)),p[1])[1] for j in range(5)]; e=np.std(F5,ddof=1)/5**.5; o['fifths']=' '.join('%.4f'%x for x in F5)
        z=a-gauss(V,*p); s=np.where((abs(V-p[1])>max(12,3*abs(p[2])))&(abs(V-p[1])<120),a-median_filter(a,61),0); j=int(np.argmin(s)); o.update(velocity_raw='%.4f'%pf[1],error='%.4f'%e,dip_depth='%.4f'%pf[0],dip_over_noise='%.1f'%(p[0]/n),line_width='%.3f'%abs(pf[2]),second_dip_fraction='%.2f'%(-s[j]/p[0]),second_dip_at=V[j]); o['bisector']='%.4f'%bisector(v,b,pf)
    except Exception as x: pass
    b=H.get('ESO DRS BARYCORR',H.get('ESO DRS BERV',H.get('ESO QC VRAD BARYCOR',0))); bv=S.radial_velocity_correction('barycentric',obstime=mid).to_value(u.km/u.s); m=(w>6868)&(w<6935); x,y=w[m]/(1+b/C),f[m]; tel.append(np.interp(g,np.log(x),y/np.interp(x,x[::20],np.clip(percentile_filter(y[::20],90,size=31),1e-9,None))).astype('f4') if m.sum()>200 else np.ones(len(g),'f4')); o['bary_header']='%.4f'%b; o['bary_minus_header']='%.4f'%(bv-b); o['programme']=r.get('programme',''); out.append(o)
    if fo is None: P=f'{OUT}{part}_{os.getpid()}.csv'; fo=open(P,'w',newline=''); W=csv.DictWriter(fo,o,lineterminator='\n'); W.writeheader()
    W.writerow(o); fo.flush()
if out: np.savez_compressed(P[:-4]+'.npz',V=V,ccf=np.array(cc),tel=np.array(tel),files=[o['file'] for o in out])
print('done',part,len(out),flush=True)
