"""TOI-2673: does TESS show a dip at the 10.86 day signal? python3 weighed/toi2673_dips.py downloads the public SPOC light curves (about 20 MB) into toi2673_lc/ if they are missing."""
import warnings; warnings.filterwarnings('ignore'); import os,glob,sys,numpy as np; from astropy.io import fits; from scipy.ndimage import median_filter
from astroquery.mast import Observations
os.makedirs('toi2673_lc',exist_ok=True)
if not glob.glob('toi2673_lc/*.fits'):
    o=Observations.query_criteria(target_name='1018843',obs_collection='TESS',dataproduct_type='timeseries'); print(o['sequence_number','t_exptime'] if len(o) else 'none'); p=Observations.get_product_list(o); p=p[[str(x).endswith('_lc.fits') and 'fast' not in str(x) for x in p['productFilename']]]
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(4) as x: list(x.map(lambda r:Observations.download_file(r['dataURI'],local_path='toi2673_lc/'+r['productFilename']),p))
T=[];F=[]
for q in sorted(glob.glob('toi2673_lc/*.fits')):
    d=fits.open(q)[1].data; t=np.array(d['TIME'],float); f=np.array(d['PDCSAP_FLUX'],float); k=np.isfinite(t)&np.isfinite(f)&(d['QUALITY']==0); t,f=t[k],f[k]/np.median(f[k]); b=np.floor(t/(10/1440)); u=np.unique(b); t=np.array([t[b==x].mean() for x in u]); f=np.array([f[b==x].mean() for x in u]); f=f/median_filter(f,145,mode='nearest'); T.append(t);F.append(f); print(q.split('-')[1],len(t),'%.0f-%.0f'%(t[0],t[-1]),'noise per 10 min %.0f ppm'%(1e6*1.48*np.median(abs(f-1))))
t=np.concatenate(T)+2457000; f=np.concatenate(F); s=1.4826*np.median(abs(f-1)); g=abs(f-1)<8*s; t,f=t[g],f[g]
ph=lambda P,T0:(t-T0+P/2)%P-P/2
x=ph(1.9126596,2460011.626285); a=abs(x)<.045; b=(abs(x)>.08)&(abs(x)<.3); print('known dip: depth %.0f +- %.0f ppm'%(1e6*(f[b].mean()-f[a].mean()),1e6*s/a.sum()**.5)); out=~(abs(x)<.07); t,f=t[out],f[out]
best=[]
for P in np.arange(10.82,10.905,.002):
    for T0 in 2459630.08+np.arange(-1,1.01,.02):
        y=ph(P,T0); a=abs(y)<.07; n=a.sum()
        if n>=12: best.append((( 1-f[a].mean())/(s/n**.5),1e6*(1-f[a].mean()),P,T0,n))
best.sort(reverse=True); print('best dip near the second signal: %.1f sigma, %.0f ppm, P %.3f T0 %.2f, n %d'%best[0]); r=np.random.default_rng(1); c=[]
for _ in range(20):
    o=r.uniform(1.5,9.3); m=max(((1-f[a].mean())/(s/a.sum()**.5) for P in np.arange(10.82,10.905,.004) for T0 in 2459630.08+o+np.arange(-1,1.01,.04) if (a:=abs(ph(P,T0))<.07).sum()>=12),default=0); c.append(m)
print('same search at 20 other phases: median %.1f, highest %.1f'%(np.median(c),max(c)),'| days covered by data at the predicted phase:',sorted({int(np.floor((q-2459630.08+5.43)/10.863)) for q in t[abs(ph(10.863,2459630.08))<.3]}))
