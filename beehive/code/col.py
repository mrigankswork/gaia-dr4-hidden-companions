"""per-order CCF shifts (colour test) and line activity of one star's HARPS-N files: col.py dir out.pkl"""
import glob,sys,os,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); from astropy.io import fits
from concurrent.futures import ProcessPoolExecutor
d=sys.argv[1]; F=sorted(glob.glob(d+'/*_ccf_*')); 
def rd(f):
    with fits.open(f) as h:
        H=h[0].header; c=h[0].data.astype(float); k='HIERARCH TNG DRS '; g=lambda q,df=np.nan: H.get('HIERARCH TNG DRS '+q,H.get('TNG DRS '+q,df)); v=H['CRVAL1']+H['CDELT1']*np.arange(c.shape[1]); r=dict(f=os.path.basename(f),mask=f.split('_ccf_')[1][:2],bjd=g('BJD'),rvc=g('CCF RVC'),rv=g('CCF RV'),err=g('CCF NOISE'),berv=g('BERV'),exp=H.get('EXPTIME'))
    s=f.split('_ccf_')[0]+'_s1d_A.fits.gz'; 
    if os.path.exists(s):
        with fits.open(s) as h: w=h[0].header['CRVAL1']+h[0].header['CDELT1']*np.arange(h[0].header['NAXIS1']); y=h[0].data.astype(float)
        w=w/(1+r['rvc']/299792.458); m=lambda a,b: y[(w>a)&(w<b)].mean(); n=lambda a,b:(w>a)&(w<b)
        e=lambda a,b: 1/np.sqrt(max(y[n(a,b)].sum(),1)); tri=lambda c0: (y*np.clip(1-abs(w-c0)/1.09,0,None))[n(c0-1.2,c0+1.2)].sum()/np.clip(1-abs(w-c0)/1.09,0,None)[n(c0-1.2,c0+1.2)].sum()
        r.update(ha=m(6562.008,6563.608)/(m(6545.495,6556.245)+m(6575.935,6584.685))*2,na=(m(5889.70,5890.20)+m(5895.67,5896.17))/(m(5805,5810)+m(6080,6100)),sidx=(tri(3933.664)+tri(3968.470))/(m(3891.07,3911.07)+m(3991.07,4011.07)),hi=m(6679.65,6680.05)/(m(6672,6676)+m(6682,6686)),sn=np.sqrt(max(m(6550,6560),0)))
    return r,v,c
if __name__=='__main__':
    with ProcessPoolExecutor(4) as ex: Z=list(ex.map(rd,F,chunksize=8))
    D=pd.DataFrame([z[0] for z in Z]); print(D.describe().round(4).to_string()); no=Z[0][2].shape[0]-1; S=np.full((len(Z),no),np.nan); E=S.copy()
    for mk in D['mask'].unique():
        I=np.where(D['mask']==mk)[0]; 
        lens={len(Z[i][1]) for i in I}; v0=D.rvc[I].median(); u=np.arange(v0-12,v0+12.01,.25)
        for j in range(no):
            Y=np.array([np.interp(u,Z[i][1],Z[i][2][j]) for i in I]); fl=Y.sum(1); ok=fl>0
            if ok.sum()<10: continue
            X=Y/np.median(Y[:,np.r_[0:10,-10:0]],axis=1,keepdims=True); T=np.nanmedian(X[ok],0); dT=np.gradient(T,u); A=np.c_[-dT,T,np.ones(len(u))]; M=np.linalg.pinv(A.T@A)@A.T; p=X@M.T; S[I,j]=p[:,0]/np.where(abs(p[:,1])>.2,p[:,1],np.nan)*1e3
    dr=(D.rvc-D.rv).values*1e3; S=S+np.nan_to_num(dr)[:,None]
    np.savez(sys.argv[2],S=S,bjd=D.bjd.values,mask=D['mask'].values.astype(str)); D.to_pickle(sys.argv[2]+'.pkl'); print('orders',no,'scatter per order',np.round(1.4826*np.nanmedian(abs(S-np.nanmedian(S,0)),0),0).tolist())
