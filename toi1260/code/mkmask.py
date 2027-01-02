"""air-line mask from the standards: a dip at the same observed wavelength in HD 127334 on Feb 28 (bary +10.4 km/s) and May 15/17 (-11.4) and HD 9407 on June 29 (+11.6) and Feb 19 (-18.2) is from Earth's air"""
import numpy as np,warnings; warnings.filterwarnings('ignore'); from astropy.io import fits; from scipy.ndimage import gaussian_filter1d as gf,maximum_filter1d as mx,percentile_filter as pf
W0=np.load('wls0.npz')['wv'][1]; C=299792458.; grid=np.exp(np.arange(np.log(4400),np.log(8750),1.2/299792.458)); dep=[]
def spec(k,M=None):
    h=fits.open(f'l1/KP.{k}_L1.fits',memmap=False); f=np.concatenate([h['GREEN_SCI_FLUX2'].data,h['RED_SCI_FLUX2'].data]).astype(float); h.close(); return np.nan_to_num(f)
from rvmlib import smap,smooth,cal
R=cal('20250518.26845.45'); h=fits.open('l1/KP.20250518.26845.45_L1.fits',memmap=False); base=np.concatenate([h['GREEN_SCI_WAVE2'].data,h['RED_SCI_WAVE2'].data]).astype(float); h.close(); res=[]
for k in('20250228.56505.59','20250517.28884.39','20250629.54115.84','20250219.18113.43'):
    w=base*(1-smooth(*smap(cal(k),R))[0]/C); f=spec(k); o=np.full((67,len(grid)),np.nan)
    for j in range(67):
        if f[j].std()==0: continue
        y=gf(f[j],1.); c=gf(pf(y,92,301),80); y=y/np.maximum(c,1); s=1 if w[j][1]>w[j][0] else -1; o[j]=np.interp(grid,w[j][::s][60:-60],y[::s][60:-60],left=np.nan,right=np.nan)
    res.append(o)
res=np.array(res); m=np.nanmax(res,axis=0); d=1-np.nanmin(np.where(np.isfinite(res).all(0),m,np.nan),axis=0); d=np.nan_to_num(d); d=d-pf(d,40,401); bad=mx(((d>.015)&(grid>5860)).astype(int),7)>0   # +-4 km/s, red of 5860 A
np.savez('airmask.npz',g=grid,bad=bad,d=d); 
for a,b in((4450,5200),(5200,5880),(6000,6270),(6330,6440),(6610,6860),(7430,7590),(7600,7690),(7750,8100),(8400,8700)): i=(grid>a)&(grid<b); print(a,b,'masked %.0f %%'%(100*bad[i].mean()),'deepest common dip %.2f'%d[i].max())
