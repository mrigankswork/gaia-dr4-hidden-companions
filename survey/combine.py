"""Turn the parts written by measure.py into final velocities.   python3 survey/combine.py <out>   reads <out>*_*.csv/.npz, writes <out>_velocities.csv. Reads no orbit, period or prediction.
Zero point: FEROS from the O2 lines of our own atmosphere (as in batch2/combine.py), weighted by its own error. HARPS: none needed. Error of each velocity: scatter of the five fifths of the line list after removing each fifth's own constant for that star, divided by sqrt(5)."""
import csv,glob,sys,collections as K; import numpy as np; C=299792.458; O=sys.argv[1]; R=[]; Y=[]
for p in sorted(glob.glob(O+'[0-9]*_*.csv')): R+=list(csv.DictReader(open(p))); Y+=list(np.load(p[:-3]+'npz')['tel'])
g=np.arange(np.log(6871),np.log(6922),1/C); Y=[np.clip(np.where(np.isfinite(y),y,1.),-.3,1.5) for y in Y]   # the clip was added after test 3: one spectrum with values near 1e8 had spoiled the O2 template for all others
n=len(R); F=[i for i,r in enumerate(R) if r['instrument']=='FEROS' and float(r['snr'])>=3 and np.ptp(Y[i])>.1 and np.mean(abs(Y[i]-np.median(Y[i]))>.8)<.05]; sh=np.zeros(n); es=np.full(n,9.)
for _ in range(8 if F else 0):
    A=np.average([np.interp(g,g-sh[i]/C,Y[i]) for i in F],0,weights=[min(float(R[i]['snr']),50)**2 for i in F]); B=np.gradient(A,g)/C; X=np.c_[np.ones(len(g)),A-A.mean(),B-B.mean()]; I=np.linalg.inv(X.T@X)
    for i in F: y=np.interp(g,g-sh[i]/C,Y[i]); q=I@X.T@y; sh[i]=np.clip(sh[i]-q[2]/q[1],-5,5); es[i]=((y-X@q).std()*I[2,2]**.5*3)/abs(q[1])
G=K.defaultdict(list)
for i,r in enumerate(R): G[r['tic'],r['instrument']].append(i)
for ii in G.values():
    ok=[i for i in ii if len(R[i]['fifths'].split())==5 and float(R[i]['dip_over_noise'])>=5]
    if len(ok)>1:
        f=np.array([[float(x) for x in R[i]['fifths'].split()] for i in ok]); d=f-np.array([float(R[i]['velocity_raw']) for i in ok])[:,None]
        d=d-np.median(d,0)
        d=d-d.mean(1)[:,None]; e=np.sqrt((d**2).sum(1)/4/5)*np.sqrt(len(ok)/(len(ok)-1)); snr=np.array([max(float(R[i]['snr']),1) for i in ok]); typ=np.median(e*snr)/snr
        for i,a,b in zip(ok,e,typ): R[i]['error']='%.4f'%np.sqrt((4*a*a+6*b*b)/10)   # 4 degrees of freedom is a noisy estimate: average it with the value expected at this signal-to-noise
good=[i for i in F if es[i]<.2]; m0=np.median(sh[good]) if len(good)>4 else 0.; SZ=.2   # FEROS zero points wander by about 0.2 km/s: a noisy O2 value is pulled towards the median in proportion to its error, and what stays unknown goes into the error
for i,r in enumerate(R):
    z,ez=float(r['bary_minus_header']),0.
    if r['instrument']=='FEROS': k=SZ**2/(SZ**2+es[i]**2); z-=m0+(sh[i]-m0)*k; ez=es[i]*k**.5
    r['zero_point_shift']='%.4f'%z; r['zero_point_error']='%.4f'%ez; r['usable']=int(float(r['dip_over_noise'] or 0)>=5 and r['velocity_raw']!='' and float(r['snr'])>=2); r['velocity_km_s']='%.4f'%(float(r['velocity_raw'])+z) if r['velocity_raw'] else ''
    if r['error']: r['error']='%.4f'%np.hypot(float(r['error']),ez)
R.sort(key=lambda r:(int(r['tic']),r['bjd_tdb'])); w=csv.DictWriter(open(O+'_velocities.csv','w',newline=''),R[0],lineterminator='\n'); w.writeheader(); w.writerows(R); print(n,'spectra,',sum(r['usable'] for r in R),'usable; FEROS',sum(r['instrument']=='FEROS' for r in R),'with a good O2 zero point',len(good))
