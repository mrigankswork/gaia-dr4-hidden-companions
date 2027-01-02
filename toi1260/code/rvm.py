"""star speeds with the full etalon drift map (order x position), every file tied to one reference file. usage: rvm.py TARGET REFFILE [scale: own|2023]. reference file = good etalon, its own nightly wavelength scale."""
import sys,glob,os,numpy as np,warnings; warnings.filterwarnings('ignore'); from astropy.io import fits; from scipy.interpolate import CubicSpline; from scipy.ndimage import gaussian_filter1d as gf
T,RF=sys.argv[1:3]; SC=sys.argv[3] if len(sys.argv)>3 else 'own'; C=299792458.; px=np.arange(4080.); K=8; edge=np.linspace(40,4040,K+1).astype(int); mid=(edge[:-1]+edge[1:])/2
AM=np.load('airmask.npz') if os.environ.get('MASK') else None; air=lambda l:np.interp(l,AM['g'],AM['bad'].astype(float))>0 if AM is not None else np.zeros(l.shape,bool)
ok=[(4450,5880),(6000,6270),(6330,6440),(6610,6860),(7430,7590),(7750,8100),(8400,8700)]; W0=np.load('wls0.npz')
def rd(f):
    h=fits.open(f,memmap=False); p=h[0].header; b=h['BARY_CORR'].data; bv=np.array(b['BARYVEL'],float); bv=bv if np.nanmax(abs(bv))>100 else bv*1000
    d=dict(f=os.path.basename(f)[3:20],tg=p['TARGNAME'].replace('TIC355867695','TOI-1260'),bjd=np.median(b['PHOTON_BJD'][b['PHOTON_BJD']>0]) if (b['PHOTON_BJD']>0).any() else b['GEOMID_BJD'][0],bv=np.nanmedian(bv),wls=p.get('WLSFILE','?').split('/')[-1],snr=p.get('SNRSC652'))
    fl=np.nan_to_num(np.concatenate([np.array([h[f'{c}_SCI_FLUX{i}'].data for i in(1,2,3)]) for c in('GREEN','RED')],1).astype(float)); sk=np.concatenate([h['GREEN_SKY_FLUX'].data,h['RED_SKY_FLUX'].data]).astype(float); hp=sk-np.apply_along_axis(lambda y:np.convolve(y,np.ones(5)/5,'same'),1,sk); sn=1.48*np.median(abs(hp[:,200:-200]),axis=1)*1.12
    d['vr']=np.maximum(gf(fl,40,axis=2),1)+sn[None,:,None]**2; d['fl']=gf(fl,1.2,axis=2); d['cf']=np.nan_to_num(np.concatenate([h['GREEN_CAL_FLUX'].data,h['RED_CAL_FLUX'].data]).astype(float))
    if 'GREEN_SCI_WAVE1' in h: d['wv']=np.concatenate([np.array([h[f'{c}_SCI_WAVE{i}'].data for i in(1,2,3)]) for c in('GREEN','RED')],1).astype(float)
    h.close()
    if d['tg']=='Sun':   # true Sun-observer speed from the ephemeris; bv = minus the rate of change of the distance
        from astropy.time import Time; from astropy.coordinates import EarthLocation,get_body_barycentric_posvel as gb; import astropy.units as U
        from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
        L=EarthLocation.from_geodetic(-155.4747,19.8260,4160.); t0=Time(p['DATE-MID'] if 'DATE-MID' in p else p['DATE-BEG'],scale='utc'); dt=30.
        def R_(t): e=gb('earth',t)[0].xyz.to_value(U.m); o=L.get_gcrs_posvel(t)[0].xyz.to_value(U.m); l=t-499*U.s; return np.linalg.norm(e+o-gb('sun',l)[0].xyz.to_value(U.m))
        d['bv0']=d['bv']; d['bv']=-(R_(t0+dt*U.s)-R_(t0-dt*U.s))/(2*dt); d['bjd']=t0.jd; print('Sun',d['f'],'speed from ephemeris %.1f m/s, header %.1f'%(d['bv'],d['bv0']),t0.iso)
    return d
fs=[f for f in sorted(glob.glob('l1/*_L1.fits')) if os.path.getsize(f)>3.3e7 and os.path.getsize(f)%2880==0]; F=[]; 
for f in fs:
    if T==fits.getheader(f)['TARGNAME'].replace('TIC355867695','TOI-1260') or RF in f: F.append(rd(f))
R=[d for d in F if d['f']==RF][0]; base=R['wv'] if SC=='own' else W0['wv']; disp=np.array([np.gradient(W0['cw'][k])/W0['cw'][k]*C for k in range(67)])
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
for d in F:
    if d is R: M=np.zeros((67,4080)); q=[0]*6
    else: M,q=smooth(*smap(d['cf'],R['cf']))
    d['w']=base*(1-M[None]/C); print(d['f'],'drift map: green median %.0f (misfit per piece %.1f, %d pieces) red %.0f (%.1f, %d)'%(q[2],q[0],q[1],q[5],q[3],q[4]),d['wls'][4:45])
F=[d for d in F if d['tg']==T]; N_={}
for d in F: d['n']=int(d['bjd']+.3); N_.setdefault(d['n'],[]).append(d)
ref=N_[int(os.environ['REFN'])] if os.environ.get('REFN') else max(N_.values(),key=lambda L:sum(np.median(d['fl'])**2/np.median(d['vr']) for d in L)); print('template night',ref[0]['n'],len(ref)); TP={}
for k in range(67):
    for i in range(3):
        w=ref[0]['w'][i,k]*(1+ref[0]['bv']/C)
        if not np.isfinite(w).all() or w.min()<=0 or not((np.diff(w)>0).all() or (np.diff(w)<0).all()): continue
        s=0
        for d in ref: l=d['w'][i,k]*(1+d['bv']/C); y=d['fl'][i,k]; o=1 if l[1]>l[0] else -1; q=CubicSpline(l[::o],y[::o])(w); s=s+q/max(np.nanmedian(q),1)*np.nanmedian(y)
        TP[i,k]=(w,s/len(ref))
for d in F:
    V=np.full((3,67),np.nan); E=V.copy(); H=np.full((3,67,2),np.nan)
    for (i,k),(w,t) in TP.items():
        l=d['w'][i,k]*(1+d['bv']/C); y=d['fl'][i,k]; v=d['vr'][i,k]; o=1 if w[1]>w[0] else -1; cs=CubicSpline(w[::o],t[::o]); m=(px>150)&(px<3930)&(v>0)&np.array(np.logical_or.reduce([(l>a)&(l<b) for a,b in ok]))&(l>w.min()+.5)&(l<w.max()-.5)&~air(d['w'][i,k])&~air(l/(1+ref[0]['bv']/C))
        if m.sum()<400 or np.median(y[m])<50: continue
        L,Y,W=l[m],y[m],1/np.sqrt(v[m]); x=(px[m]-2040)/2040; s=0.
        try:
            for _ in range(7):
                z=cs(L*(1-s/C)); g=-cs(L*(1-s/C),1)*L/C; A=np.c_[z,z*x,z*x*x,z*x**3,g]*W[:,None]; c=np.linalg.lstsq(A,Y*W,rcond=None)[0]; r=Y*W-A@c; sd=1.48*np.median(abs(r)); W=np.where(abs(r)>5*sd,0,W); s+=np.clip(c[4]/c[0],-3000,3000)
            V[i,k]=s; E[i,k]=np.sqrt(np.linalg.pinv(A.T@A)[4,4])*max(sd,1)/abs(c[0])
        except Exception: pass
    d['V'],d['E']=V,E
np.savez(f'map_{T}_{SC}{"m" if AM is not None else ""}.npz',V=np.array([d['V'] for d in F]),E=np.array([d['E'] for d in F]),bjd=np.array([d['bjd'] for d in F]),n=np.array([d['n'] for d in F]),f=np.array([d['f'] for d in F]),ref=ref[0]['n'],bv=np.array([d['bv'] for d in F]),snr=np.array([float(d['snr'] or 0) for d in F]))
