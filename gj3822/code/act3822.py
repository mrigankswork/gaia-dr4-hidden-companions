import pandas as pd,numpy as np,hs
h=pd.read_csv('../../rvbank/HARPS_RVBank_ver02.csv',low_memory=False); h=h[h.target=='GJ3822'].copy(); cols=[c for c in h.columns if any(k in c.lower() for k in('halpha','nad','crx','dlw','smw','s_ind','sindex','rhk','fwhm','bis','contrast')) and not c.startswith('e_')]; print(cols)
t=h.BJD.astype(float).values-2400000; v=pd.to_numeric(h.RV_mlc_nzp).values; B=np.c_[np.ones(len(t)),(t-t.mean())/1000]; fr=np.arange(1/2300,1/10,1/1770/5); rng=np.random.default_rng(0)
X=hs.kepl(t,np.log(630.4),0,0,0); J=np.load('mc3822.npy'); x=np.median(J[:,:5],0); M=hs.kepl(t,*x[:4])[:,0]*x[4]
for c in cols:
    u=pd.to_numeric(h[c],errors='coerce').values; ok=np.isfinite(u); md=np.nanmedian(u); sd=1.4826*np.nanmedian(abs(u-md)); ok&=abs(u-md)<6*max(sd,1e-9)
    if ok.sum()<40: continue
    r=hs.lin(B[ok],u[ok],np.ones(ok.sum()))[1]; s=r.std(); z,cc=hs.pg(t[ok],B[ok],u[ok]/s,np.ones(ok.sum()),1/fr); G=ok.sum()/2*np.log(cc/(cc-z)); nr=abs(np.log(1/fr/632))<.08
    sh=[]
    for _ in range(40): k=rng.permutation(r); z,cc=hs.pg(t[ok],B[ok],k/s,np.ones(ok.sum()),1/fr); sh.append((ok.sum()/2*np.log(cc/(cc-z))).max())
    print('%-16s n %d best %.1f d %.1f (shuffles max %.1f) near 632 d %.1f r with speeds %.2f, with orbit %.2f'%(c,ok.sum(),1/fr[G.argmax()],G.max(),max(sh),G[nr].max(),np.corrcoef(u[ok],v[ok])[0,1],np.corrcoef(r,M[ok])[0,1]))
