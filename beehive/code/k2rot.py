import glob,numpy as np; from astropy.io import fits
for f in sorted(glob.glob('k2lc/*.fits')):
    try: h=fits.open(f)
    except Exception as e: print(f,e); continue
    d=h[1].data; n=[c.upper() for c in d.columns.names]; t=d[d.columns.names[0]] if 'sff' in f else d['TIME']; y=d['FCOR'] if 'FCOR' in n else d['FLUX']; q=(d['QUALITY']&(2**0|2**1|2**2|2**3|2**5|2**6|2**7|2**8|2**14|2**15))==0 if 'QUALITY' in n else np.ones(len(t),bool); ok=np.isfinite(t)&np.isfinite(y)&q; t,y=t[ok],y[ok]/np.median(y[ok]); tb=np.arange(t.min(),t.max(),.25); b=np.array([np.median(y[(t>=a)&(t<a+.25)]) if ((t>=a)&(t<a+.25)).sum()>2 else np.nan for a in tb]); g=np.isfinite(b); T,Y=tb[g],b[g]; Y=Y-np.polyval(np.polyfit(T,Y,2),T); lag=np.arange(1,45,.25); ac=[]
    for L in lag: z=np.interp(T+L,T,Y,right=np.nan); m=np.isfinite(z); ac.append(np.corrcoef(Y[m],z[m])[0,1])
    ac=np.array(ac); pk=[(round(lag[i],2),round(ac[i],2)) for i in range(2,len(ac)-2) if ac[i]==ac[max(0,i-6):i+7].max()][:5]; fr=np.arange(1/45,1/1.5,.0005); pw=[np.abs((Y*np.exp(-2j*np.pi*T*x)).sum())**2 for x in fr]; r=np.median(np.abs(np.diff(y)))*1.05; print(f[5:60],'span %.0f'%np.ptp(t),'amplitude (5-95%%) %.2f %%'%(100*np.ptp(np.percentile(Y,[5,95]))),'best sine %.2f d'%(1/fr[np.argmax(pw)]),'autocorr peaks',pk,'noise %.0f ppm'%(r*1e6))
