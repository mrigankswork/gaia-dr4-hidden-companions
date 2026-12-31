"""Velocities from the per-order CCFs: each order's CCF against that order's own mean CCF (shift, depth, width, continuum fitted linearly). Gives velocity, blue-red slope, line-width index."""
import sys,glob,csv,numpy as np; from astropy.io import fits
D,OUT=sys.argv[1:3]; F=sorted(glob.glob(D+'/*.fits')); C=[];E=[];H=[]
for p in F:
    h=fits.open(p); a=h[1].data.astype(float); e=h[2].data.astype(float); k=h[0].header; C.append(a);E.append(e);H.append((k['ESO QC BJD'],k['ESO QC CCF RV']*1000,k['ESO QC CCF RV ERROR']*1000,k['ESO QC CCF FWHM']*1000,k['ESO QC CCF CONTRAST'],k.get('ESO QC ORDER50 SNR',np.nan),k['ESO RV START'],k['ESO RV STEP'],k['ESO QC CCF FLUX ASYMMETRY']*1000))
C,E,H=np.array(C),np.array(E),np.array(H); print(C.shape,'grid',H[0,6:8]); v=H[0,6]+H[0,7]*np.arange(C.shape[2]); no=C.shape[1]-1
flux=np.nanmedian(C[:,:no,:],axis=2); good=np.where(((flux>0)&np.isfinite(C[:,:no]).all(2)).mean(0)>.8)[0]; med=np.median(H[:,1]); base=abs(v*1000-med)>8000
sel=abs(H[:,1]-med)<80; print('orders with flux',len(good),'spectra kept',sel.sum()); V=[];S=[];W=[];Dp=[]
for o in good:
    a=C[:,o,:]; c=np.median(a[:,base],axis=1); bad=~(np.isfinite(a).all(1)&(c>0)); c[bad]=np.nan; n=a/c[:,None]; er=E[:,o,:]/c[:,None]; u=sel&~bad; m=np.average(n[u],axis=0,weights=1/np.nanmedian(er[u],axis=1)**2) ; depth=1-m.min()
    if depth<.03 or not np.isfinite(depth): continue
    g=np.gradient(m,v*1000); g2=np.gradient(g,v*1000); A=np.c_[-g,g2*1e6,m-1,np.ones(len(v)),(v-v.mean())]; vv=[];ss=[];w2=[];ok=abs(v*1000-med)<9000
    for i in range(len(F)):
        s=er[i]; q=ok&np.isfinite(s)&(s>0); w=1/s[q]; X=A[q]*w[:,None]; y=(n[i]-m)[q]*w
        if bad[i] or q.sum()<20: vv.append(np.nan);ss.append(np.nan);w2.append(np.nan); continue
        try: Ci=np.linalg.inv(X.T@X)
        except Exception: Ci=np.full((5,5),np.nan)
        b=Ci@(X.T@y); vv.append(b[0]); ss.append(Ci[0,0]**.5); w2.append(b[1])
    V.append(vv);S.append(ss);W.append(w2);Dp.append(o)
V,S,W=np.array(V),np.array(S),np.array(W); Dp=np.array(Dp); V=V-np.array([np.average(np.nan_to_num(a[sel]),weights=np.nan_to_num(1/b[sel]**2)) for a,b in zip(V,S)])[:,None]
# extra scatter per order
r=V[:,sel]-np.nanmedian(V[:,sel],axis=0); x=1.4826*np.nanmedian(abs(r),axis=1); sc=np.maximum(1,x/np.nanmedian(S[:,sel],axis=1)); S2=S*sc[:,None]; w=np.nan_to_num(1/S2**2); rv=np.sum(w*np.nan_to_num(V),0)/w.sum(0)
for _ in range(3): z=abs(V-rv)/S2; w=np.nan_to_num(1/S2**2)*(z<4); rv=np.sum(w*np.nan_to_num(V),0)/w.sum(0)
er=w.sum(0)**-.5*np.sqrt(np.sum(w*np.nan_to_num(V-rv)**2,0)/((w>0).sum(0)-1)); lam=(Dp-Dp.mean())/np.ptp(Dp); crx=np.array([np.polyfit(lam[w[:,i]>0],V[w[:,i]>0,i],1,w=w[w[:,i]>0,i]**.5)[0] for i in range(len(F))]); ww=np.sum(w*np.nan_to_num(W-np.nanmedian(W[:,sel],axis=1)[:,None]),0)/w.sum(0)
b=Dp<np.median(Dp); part=lambda k:np.sum(w[k]*np.nan_to_num(V[k]),0)/w[k].sum(0)
with open(OUT,'w') as f:
    f.write('file,bjd,rv,rv_err,crx,width,rv_blue,rv_red,drs_rv,drs_err,fwhm,contrast,snr50,asym\n')
    for i in np.argsort(H[:,0]): f.write(','.join([F[i].split('/')[-1][:-5]]+['%.6f'%H[i,0]]+['%.4f'%x for x in(rv[i],er[i],crx[i],ww[i],part(b)[i],part(~b)[i],H[i,1]-med,H[i,2],H[i,3],H[i,4],H[i,5],H[i,8])])+'\n')
k=sel; print('orders used',len(Dp),'my error median %.2f'%np.median(er[k]),'my rms %.2f'%rv[k].std(),'DRS error %.2f rms %.2f'%(np.median(H[k,2]),H[k,1].std()),'difference rms %.2f'%(rv[k]-(H[k,1]-H[k,1].mean())).std())
i=np.argsort(H[:,0]); d=np.diff(H[i,0]); print('close pairs (<1.5 d): scatter/sqrt2 mine %.2f DRS %.2f'%tuple(1.4826*np.median(abs(np.diff(x[i])[(d<1.5)&k[i][1:]&k[i][:-1]]))/2**.5 for x in(rv,H[:,1])),'n',((d<1.5)).sum())
