import sys,warnings; warnings.filterwarnings('ignore'); import numpy as np; key,Ps,rot,ra,dec=sys.argv[1],[float(x) for x in sys.argv[2].split(',')],float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]); sys.argv=['x',key]; exec(open('gpper.py').read().split('z0s=[')[0]); from astropy.coordinates import get_body,SkyCoord,EarthLocation; from astropy.time import Time; import astropy.units as u
q=R[R.key==key]; T=Time(t+2400000,format='jd'); loc=EarthLocation(lat=28.754*u.deg,lon=-17.889*u.deg,height=2387*u.m); m=get_body('moon',T,loc); s_=get_body('sun',T,loc); st=SkyCoord(ra*u.deg,dec*u.deg); sep=m.transform_to('icrs').separation(st,origin_mismatch='ignore').deg; el=m.separation(s_,origin_mismatch='ignore').deg; ill=(1-np.cos(np.radians(el)))/2; bv=np.array([q.berv.values[np.argmin(abs(q.bjd.values-2400000-x))] for x in t]); vst=q.rv.median(); print(key,'star %.1f km/s, earth speed range %.1f to %.1f; nights with bright moon (>50%%) closer than 40 deg: %d of %d'%(vst,bv.min(),bv.max(),((ill>.5)&(sep<40)).sum(),n))
def f2(z,ps,idx,ret=False):
    L=ch(z); 
    if L is None: return 1e9
    K=(L@L.T)[np.ix_(idx,idx)]; L=np.linalg.cholesky(K); ti=t[idx]; A=np.column_stack([v[idx]]+[g(TAU*(ti-57000)/p) for p in ps for g in(np.cos,np.sin)]); X=solve_triangular(L,A,lower=True); r,M=X[:,0],X[:,1:]
    if not len(ps): return .5*r@r+np.log(np.diag(L)).sum()
    Cc=np.linalg.inv(M.T@M); th=Cc@(M.T@r); return (th,Cc) if ret else .5*r@r-.5*th@(M.T@r)+np.log(np.diag(L)).sum()
def go(nm,idx,ps=Ps):
    z0=[np.array([.5,np.log(15),3.,rot,-.6]),np.array([.5,np.log(25),2.7,rot,0.])]; op=dict(maxiter=500,adaptive=True); a=min((minimize(f2,z,((),idx),method='Nelder-Mead',options=op) for z in z0),key=lambda m:m.fun); b=min((minimize(f2,z,(ps,idx),method='Nelder-Mead',options=op) for z in z0),key=lambda m:m.fun); th,Cc=f2(b.x,ps,idx,True); o=[]
    for j in range(len(ps)): h=th[2*j:2*j+2]; k=np.hypot(*h); w=h/k; o.append('K %.1f+-%.1f ph %.2f'%(k,(w@Cc[2*j:2*j+2,2*j:2*j+2]@w)**.5,np.arctan2(h[1],h[0])/TAU))
    print('  %-34s n %d gain %.1f '%(nm,len(idx),a.fun-b.fun),' | '.join(o),flush=True); return b
I=np.arange(n); b=go('all nights',I); go('moon far or faint',I[~((ill>.5)&(sep<40))]); go('earth speed below 15 km/s',I[bv<15]); go('without 2012-13 season',I[t>56450]); go('only main data set',I[B[:,0]>0] if B[:,0].sum()>n/2 else I[B.argmax(1)==B.sum(0).argmax()])
cn=np.r_[[abs(B.argmax(1)-B.sum(0).argmax())]]; sn=(t/182.6).astype(int)
for k in np.unique(sn):
    if 3<(sn==k).sum()<n*.45: go('without season starting %s'%Time(t[sn==k].min()+2400000,format='jd').iso[:7],I[sn!=k])
dr=[]
for i in range(n): th,_=f2(b.x,Ps,np.delete(I,i),True); dr.append([np.hypot(*th[2*j:2*j+2]) for j in range(len(Ps))])
dr=np.array(dr); print('  leaving out one night at a time: strength stays within',' | '.join('%.1f to %.1f'%(dr[:,j].min(),dr[:,j].max()) for j in range(len(Ps))))
