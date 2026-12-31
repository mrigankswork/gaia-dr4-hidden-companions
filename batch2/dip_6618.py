"""TOI-6618: fit of the TESS dip (size, impact parameter, scaled orbit). Needs astropy and the MAST data validation time series for TIC 350432166 (SPOC 5.0.125, dated 27 April 2026, *_dvt.fits).
python3 batch2/dip_6618.py 0 0 FILE prints the depth of each dip and searches for other dips; python3 batch2/dip_6618.py SEED STEPS FILE writes mcSEED.npy.
Dip number 4 is left out of the fit: the data restart in the middle of it, on a steep ramp after a gap, and its depth comes out far too small."""
import numpy as np,sys; from astropy.io import fits; rng=np.random.default_rng(int(sys.argv[1])); d=fits.open(sys.argv[3])[1].data; t=np.array(d['TIME'],float); f=np.array(d['LC_DETREND'],float); k=np.isfinite(t)&np.isfinite(f); t,f=t[k],f[k]; P,T0=35.789,2997.4623; ph=(t-T0+P/2)%P-P/2; n=np.round((t-T0)/P).astype(int); m=(abs(ph)<.75)&(n!=4)   # orbit 4: the data restart inside the dip, on a steep ramp after a gap
if sys.argv[1]=='0':
    s=1.4826*np.median(abs(f[abs(ph)>1]-np.median(f[abs(ph)>1]))); print('points',len(f),'noise per 2 min %.0f ppm'%(s*1e6),'orbits with data in the dip',sorted(set(n[abs(ph)<.1])))
    for i in sorted(set(n[abs(ph)<.15])): q=(n==i)&(abs(ph)<.13); o=(n==i)&(abs(ph)>.22)&(abs(ph)<.7); print(' orbit',i,'depth %.0f +- %.0f'%(1e6*(f[o].mean()-f[q].mean()) if o.any() else np.nan,1e6*s/q.sum()**.5),q.sum())
    b=np.arange(-.3,.31,.03); print('shape',[(round((x+.015)*24,1),round(1e6*f[(ph>=x)&(ph<x+.03)].mean())) for x in b[:-1]])
    # secondary dip anywhere: 8.7 h box at every phase
    best=[]
    for c in np.arange(1,P-1,.1): q=abs((t-T0-c+P/2)%P-P/2)<.18; o=(abs((t-T0-c+P/2)%P-P/2)<.6)&~q; best.append(((f[o].mean()-f[q].mean())/(s/max(q.sum(),1)**.5),c/P,1e6*(f[o].mean()-f[q].mean()))) if q.sum()>200 and o.sum()>200 else None
    best.sort(reverse=True); print('deepest other dips (sigma,phase,ppm)',[tuple(np.round(b,2)) for b in best[:3]]); sys.exit()
t,f,ph,n=t[m],f[m],ph[m],n[m]; b=np.round(ph/.007)*.007; u=np.unique(b); Y=np.array([f[b==x].mean() for x in u]); X=np.array([ph[b==x].mean() for x in u]); c=np.array([(b==x).sum() for x in u]); s=1.4826*np.median(abs(f[abs(ph)>.3]-np.median(f[abs(ph)>.3]))); S=s/c**.5
g=np.arange(400)+.5; r=np.sqrt(g/400); th=np.pi*(1+5**.5)*g; dx,dy=r*np.cos(th),r*np.sin(th)
def model(x,k,b,aR,u1,u2): A=aR*np.sin(2*np.pi*x/P); R=np.hypot(A[:,None]+k*dx,b*np.cos(2*np.pi*x/P)[:,None]+k*dy); mu=np.sqrt(np.clip(1-R*R,0,1)); I=np.where(R<1,1-u1*(1-mu)-u2*(1-mu)**2,0); return 1-k*k*I.mean(1)/(1-u1/3-u2/6)
def lp(p):
    k,b,aR,u1,u2,dT,z,j=p
    if not(0<k<.2 and 0<=b<1 and 5<aR<80 and 0<u1<1 and 0<u2<.7 and .5<j<4): return -np.inf
    y=np.ones(len(X)); q=abs(X-dT)<.35; y[q]=model(X[q]-dT,k,b,aR,u1,u2); return -.5*(((Y-1-0*y-(y-1)-z)/(S*j))**2).sum()-len(Y)*np.log(j)-.5*((u1-.25)/.1)**2-.5*((u2-.29)/.1)**2
if abs(np.median(Y))<.5: Y=Y+1
W=24; Z=np.array([[rng.normal(.048,.002),rng.uniform(.05,.6),rng.normal(29,2),rng.normal(.25,.05),rng.normal(.29,.05),rng.normal(0,.003),rng.normal(0,3e-5),rng.uniform(1,1.5)] for _ in range(W)]); L=np.array([lp(z) for z in Z]); keep=[]; N=int(sys.argv[2])
for it in range(N):
    for h in(0,1):
        for i in range(h,W,2):
            o=Z[rng.choice(np.arange(1-h,W,2))]; zz=(1+rng.random())**2/2; q=o+zz*(Z[i]-o); l=lp(q)
            if np.log(rng.random())<7*np.log(zz)+l-L[i]: Z[i],L[i]=q,l
    if it>N*.4: keep.append(np.c_[Z,L].copy())
np.save(f'mc{sys.argv[1]}.npy',np.array(keep))
