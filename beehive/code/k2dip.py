import numpy as np; from astropy.io import fits; from scipy.signal import medfilt; import hs
def orb(f,N,j): C=np.load(f); return C[:,5*j:5*j+5]
for ep,nm,f,N in ((212021375,'JS 142','k142_1.npy',1),(211958260,'JS 196','k196_1.npy',2)):
    for c in ('05','18'):
        d=fits.open(f'k2lc/hlsp_everest_k2_llc_{ep}-c{c}_kepler_v2.0_lc.fits')[1].data; q=(d['QUALITY']&(2**0|2**1|2**2|2**3|2**5|2**6|2**7|2**8|2**14|2**15))==0; ok=np.isfinite(d['TIME'])&np.isfinite(d['FLUX'])&q; t=d['TIME'][ok]+54833; y=d['FLUX'][ok]/np.median(d['FLUX'][ok]); tr=medfilt(y,49); r=y/tr-1; s=1.4826*np.median(abs(r)); b=np.array([np.median(r[i:i+6]) for i in range(0,len(r)-6,3)]); tb=t[::3][:len(b)]; print(nm,'C'+c,'days %.0f-%.0f'%(t.min(),t.max()),'noise %.0f ppm, deepest 3-hour dip %.0f ppm at %.2f'%(s*1e6,b.min()*1e6,tb[b.argmin()]))
        for j in range(N):
            C=orb(f,N,j); C=C[np.random.default_rng(0).choice(len(C),800)]; P0=np.median(np.exp(C[:,0])); tc=[]
            g=np.arange(t.min()-5,t.max()+5,.25)
            for x in C:
                e=x[1]**2+x[2]**2; w=np.arctan2(x[2],x[1]); nu=np.pi/2-w; E=2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2),np.sqrt(1+e)*np.cos(nu/2)); M=E-e*np.sin(E); p=np.exp(x[0]); T0=57000+p*(x[3]+M/2/np.pi); n=np.arange(-60,60); z=T0+n*p; tc+=[a for a in z if t.min()-3<a<t.max()+3]
            if tc: tc=np.array(tc); print('    orbit %d: crossing would fall at %.1f +- %.1f (share of draws inside: %.2f)'%(j+1,np.median(tc),tc.std(),len(tc)/800))
            else: print('    orbit',j+1,'no crossing inside this campaign')
