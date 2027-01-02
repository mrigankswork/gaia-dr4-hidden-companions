import numpy as np
from astropy.io import fits
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d as gf
C=299792458.; px=np.arange(4080.); K=8; edge=np.linspace(40,4040,K+1).astype(int); mid=(edge[:-1]+edge[1:])/2; W0=np.load("wls0.npz"); disp=np.array([np.gradient(W0["cw"][k])/W0["cw"][k]*C for k in range(67)])
def cal(k):
    h=fits.open(f"l1/KP.{k}_L1.fits",memmap=False); c=np.nan_to_num(np.concatenate([h["GREEN_CAL_FLUX"].data,h["RED_CAL_FLUX"].data]).astype(float)); h.close(); return c
def smap(a,b):
    S=np.full((67,K),np.nan); E=S.copy()
    for k in range(67):
        t=gf(np.clip(b[k],-500,np.percentile(b[k],99.9)),1.); y=gf(np.clip(a[k],-500,np.percentile(a[k],99.9)),1.); ta,ya=t.std(),y.std()
        if not(ta>0 and ya>0): continue
        t=t/ta; y=y/ya; cs=CubicSpline(px,t); f=slice(40,4040); gr=np.arange(-4,4.01,.25); s0=gr[int(np.argmax([np.corrcoef(cs(px[f]-s),y[f])[0,1] for s in gr]))]
        for j in range(K):
            m=slice(edge[j],edge[j+1]); u=px[m]; x=(u-u.mean())/250; s=s0
            try:
                for _ in range(8): z=cs(u-s); g=-cs(u-s,1); A=np.c_[z,z*x,z*x*x,np.ones(len(u)),x,x*x,g]; q=np.linalg.lstsq(A,y[m],rcond=None)[0]; r=y[m]-A@q; s+=np.clip(q[-1]/q[0],-.3,.3)
                e=np.sqrt(np.linalg.pinv(A.T@A)[-1,-1]*np.var(r)*2.5)/abs(q[0]); r2=1-np.var(r)/np.var(y[m]); dv=np.median(disp[k][m])
                if r2>.3 and e*abs(dv)<80: S[k,j]=s*dv; E[k,j]=e*abs(dv)
            except Exception: pass
    return S,E
def smooth(S,E):
    M=np.zeros((67,4080)); q_=[]
    for a,b in((0,35),(35,67)):
        kk,jj=np.meshgrid(np.arange(a,b),np.arange(K),indexing='ij'); s,e=S[a:b].ravel(),np.hypot(E[a:b].ravel(),6); kk=(kk.ravel()-(a+b)/2)/((b-a)/2); jj=(mid[jj.ravel()]-2040)/2040; B=lambda k,p:np.stack([k**i*p**j for i in range(5) for j in range(4) if i+j<6],-1); m=np.isfinite(s)&np.isfinite(e)
        for _ in range(8): q=np.linalg.lstsq(B(kk,jj)[m]/e[m,None],s[m]/e[m],rcond=None)[0]; r=s-B(kk,jj)@q; sd=1.48*np.nanmedian(abs(r[m])); m=np.isfinite(r)&(abs(r)<4*np.maximum(e,sd))
        q_+=[sd,m.sum(),np.median((B(kk,jj)@q))]; K2,P2=np.meshgrid((np.arange(a,b)-(a+b)/2)/((b-a)/2),(px-2040)/2040,indexing='ij'); M[a:b]=B(K2,P2)@q
    return M,q_
