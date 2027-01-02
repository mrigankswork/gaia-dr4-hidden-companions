"""second, independent speed measurement: each full spectrum against the star's own average, in 30-A pieces, no line mask. tm.py folder name"""
import glob,sys,os,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); from astropy.io import fits; from scipy.ndimage import uniform_filter1d
d,n=sys.argv[1:3]; c=299792458.; F=sorted(glob.glob(d+'/*_s1d_A.fits.gz')); g=np.exp(np.arange(np.log(4050),np.log(6850),1.6e-6*1.7)); Y=np.full((len(F),len(g)),np.nan,np.float32); H=[]
for i,f in enumerate(F):
    try:
        with fits.open(f) as h: q=h[0].header; y=h[0].data.astype(float); w=q['CRVAL1']+q['CDELT1']*np.arange(len(y)); k=lambda x:q.get('HIERARCH TNG DRS '+x,q.get('TNG DRS '+x,np.nan)); H.append((os.path.basename(f),k('BJD'),k('BERV')))
    except Exception as e: H.append((os.path.basename(f),np.nan,np.nan)); print('bad',f,e); continue
    Y[i]=np.interp(g,w,y)
H=pd.DataFrame(H,columns=['f','bjd','berv']); ok=np.isfinite(H.bjd.values)&(np.nanmedian(Y,1)>0); Y,H,F=Y[ok],H[ok].reset_index(drop=True),[f for f,o in zip(F,ok) if o]; print(n,len(Y),'spectra, pixels',len(g)); 
tell=[(5868,6000),(6270,6335),(6465,6600)]; E=np.exp(np.arange(np.log(4060),np.log(6840),.0065)); S=[];ED=[];cen=[]
sn=np.nanmedian(Y,1)
for a,b in zip(E[:-1],E[1:]):
    if any(a<y_ and b>x_ for x_,y_ in tell): continue
    m=(g>=a)&(g<b); X=Y[:,m].astype(float); u=np.linspace(-1,1,m.sum()); X=X/np.median(X,1)[:,None]; sh=np.zeros(len(X)); V=np.vander(u,3)
    for it in range(4):
        # align, average, derivative
        A_=np.array([np.interp(u,u-sh[i]/c/2.72e-6*(u[1]-u[0]),X[i]) for i in range(len(X))]) if it else X
        for _ in range(2): T=np.average(A_,axis=0,weights=sn); A_=np.array([a_/(V@np.linalg.lstsq(V*T[:,None],a_,rcond=None)[0]) for a_ in A_])
        T=np.median(A_[sn>np.percentile(sn,20)],0); T=uniform_filter1d(T,3); dT=np.gradient(T)/(2.72e-6*c); M=np.c_[-dT,T[:,None]*V]; P_=np.linalg.pinv(M)
        sol=X@P_.T; r=X-sol@M.T; s_=1.4826*np.median(abs(r),1)[:,None]; W=abs(r)<4*s_; X2=np.where(W,X,sol@M.T); sol=X2@P_.T; sh=sol[:,0]/sol[:,3]; sh-=np.median(sh)
    S.append(sh); ED.append(r.std(1)*np.sqrt(np.linalg.inv(M.T@M)[0,0])); cen.append((a+b)/2)
S,ED,cen=np.array(S).T,np.array(ED).T,np.array(cen); S-=np.median(S,0); sd=1.4826*np.median(abs(S-np.median(S,1)[:,None]),0); np.savez(f'tm_{n}.npz',S=S,ED=ED,cen=cen,sd=sd,bjd=H.bjd.values,berv=H.berv.values); W=1/(ED**2+5.**2); med=np.median(S,1)[:,None]; W=np.where(abs(S-med)>4*np.hypot(ED,8),0,W); v=(S*W).sum(1)/W.sum(1); e=1/np.sqrt(W.sum(1))*np.sqrt(np.maximum(((S-v[:,None])**2*W).sum(1)/((W>0).sum(1)-1),1)); pd.DataFrame(dict(bjd=H.bjd,v=v,e=e,f=H.f)).to_csv(f'tm_{n}.csv',index=False); print(n,'pieces',len(cen),'typical error %.1f m/s, scatter %.1f'%(np.median(e),v.std()))
