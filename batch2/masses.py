"""Orbit and companion mass from Gaia DR4 and the ESO spectra together, for every star with at least 3 usable spectra.  python3 batch2/masses.py [measured.csv]  -> batch2/masses.csv
Period and dip time are tied to their TESS values within the published errors. Ground errors get an extra term (at least 0.15 km/s for FEROS, 0.05 for HARPS) raised until the ground velocities fit the orbit. Host mass from the TIC, 12% error. Radius from the dip depth, wrong for grazing or diluted dips."""
import csv,sys; sys.path.insert(0,'batch2'); from draws import *; from scipy.optimize import least_squares
rd=lambda p:list(csv.DictReader(open(p))); PR={r['file']:r for r in rd('batch2/predictions.csv')}; ME=rd(sys.argv[1] if len(sys.argv)>1 else 'batch2/measured.csv'); OUT=[]; EX={r['file'] for r in rd('batch2/excluded.csv')}; ONLY=sys.argv[2].split(',') if len(sys.argv)>2 else None
def solve(r,D,use_gaia=True,use_eso=True):
    P0,T00,sP=[float(r[k]) for k in('period_d','mid_time_bjd','period_err_d')]; t,v,s=load(f"batch2/gaia_rv/TIC{r['tic']}.csv"); tg=np.array([float(PR[d['file']]['bjd_tdb']) for d in D]); vg,eg=[np.array([float(d[k]) for d in D]) for k in('velocity_km_s','error_km_s')]; H=np.array([d['instrument']=='HARPS' for d in D]); fl=np.where(H,.05,.15)
    q0=draws_scale(r,t,v,s); s=s*q0**.5; mod=lambda p,T:p[2]*basis((T-p[4])/p[3],np.array([[min(p[0]**2+p[1]**2,.97)]]),np.array([[np.arctan2(p[1],p[0])]]))[0]; jit=1.
    Ta,Va,Ea=np.r_[tg,t],np.r_[vg,v],np.r_[np.hypot(eg,.4),np.hypot(s,.1)]; C=[]
    for z in(-1.5,0,1.5):   # the best starting points from a grid search over all velocities together
        G=Fit(Ta,Va,Ea,P0+z*sP,T00,E,W).solve(); g=np.where(G['Kall']>0,G['gain'],-1e9)
        for lo,hi in((0,.2),(.2,.45),(.45,.81)): i=int(np.argmax(np.where((E[:,0]>=lo)&(E[:,0]<hi),g,-1e10))); C.append((g[i],E[i,0],W[i,0],G['Kall'][i],P0+z*sP))
    C=sorted(C,key=lambda c:-c[0])[:4]
    for _ in range(8):
        J=fl*jit
        def res(p): return np.concatenate(([(vg-p[5]-p[6]*H-mod(p,tg))/np.hypot(eg,J)] if use_eso else [])+([(v-p[7]-mod(p,t))/s] if use_gaia else [])+[[(p[3]-P0)/sP,(p[4]-T00)/.003,p[6]/.2,(p[7]-p[5])/.5]])
        S=[least_squares(res,[max(e0,.01)**.5*np.cos(w0),max(e0,.01)**.5*np.sin(w0),max(k0,.3),p0,T00,vg.mean(),0,v.mean()] if not isinstance(e0,np.ndarray) else e0,x_scale=[.1,.1,1,sP,1e-3,1,.1,1],max_nfev=150) for _,e0,w0,k0,p0 in C]; C=[(0,min(S,key=lambda x:x.cost).x,0,0,0)]
        b=min(S,key=lambda x:x.cost); c2=(b.fun[:len(tg)]**2).sum(); dof=max(len(tg)-(3 if use_gaia else 4),1)
        if not use_eso or c2<=dof*1.05: break
        jit*=max(1.05,(c2/dof)**.5)
    return b,np.linalg.pinv(b.jac.T@b.jac),J,t,v,s,tg,vg,eg
def grid_posterior(r,J,t,v,s,tg,vg,eg,H,rng,n=20000):
    """Exact sampling of K, e and period on a fine grid (velocity zero points solved exactly). Used when there are fewer than 7 ground velocities, where the usual error estimate is too optimistic."""
    P0,T00,sP=[float(r[k]) for k in('period_d','mid_time_bjd','period_err_d')]; Eg,Wg=grid(np.arange(0,.9,.01),np.arange(0,360,3)); T=np.r_[tg,t]; y=np.r_[vg,v,0,0]; w=1/np.r_[np.hypot(eg,J),s,.2,.5]; k=len(tg); Z=np.zeros((len(y),3)); Z[:,0]=np.r_[np.ones(len(T)),0,0]; Z[:k,1]=H; Z[k:len(T),2]=1; Z[len(T),1]=1; Z[len(T)+1,2]=1   # columns: ground zero point, HARPS-FEROS, Gaia-ground
    Zw=Z*w[:,None]; U,_=np.linalg.qr(Zw); pr=lambda a:a-(a@U)@U.T; yw=pr(y*w); L=[]; Ks=[]; Vs=[]; zs=np.linspace(-2.4,2.4,9)
    for z in zs:
        B=np.zeros((len(Eg),len(y))); B[:,:len(T)]=basis((T-T00)/(P0+z*sP),Eg,Wg); B=pr(B*w); xx=(B*B).sum(1); K=(B@yw)/xx; L.append(np.where(K>0,.5*K*K*xx-.5*np.log(xx),-1e9)-z*z/2); Ks.append(K); Vs.append(1/xx)
    L=np.array(L); p=np.exp(L-L.max()).ravel(); j,i=np.divmod(rng.choice(p.size,n,p=p/p.sum()),len(Eg)); return np.abs(np.array(Ks)[j,i]+rng.normal(size=n)*np.array(Vs)[j,i]**.5),Eg[i,0],np.degrees(Wg[i,0]),P0+zs[j]*sP
def draws_scale(r,t,v,s): F=Fit(t,v,s,float(r['period_d']),float(r['mid_time_bjd']),E,W); return F.solve()['scale']
if __name__=='__main__':
  for n,r in enumerate(rd('batch2/targets.csv')):
    D=[d for d in ME if d['tic']==r['tic'] and str(d['usable'])=='1' and d['file'] in PR and d['file'] not in EX]
    if len(D)<3 or r['tic']=='278825345' or (ONLY and r['tic'] not in ONLY): continue
    rng=np.random.default_rng([2029,n]); b,Cv,J,t,v,s,tg,vg,eg=solve(r,D); X=rng.multivariate_normal(b.x,Cv,20000); e=X[:,0]**2+X[:,1]**2; X,e=X[e<.95],e[e<.95]
    if len(tg)<7: K_,e,_,P_=grid_posterior(r,J,t,v,s,tg,vg,eg,np.array([d['instrument']=='HARPS' for d in D]),rng); X=np.zeros((len(e),8)); X[:,2],X[:,3]=K_,P_
    M=float(r['host_mass_sun']); m=companion_mass(X[:,3],np.abs(X[:,2]),rng.normal(M,.12*M,len(e)).clip(.1),e); q=np.percentile(m,[16,50,84]); k=len(tg); R=(float(r['depth_ppm'] or 0)*1e-6)**.5*float(r['host_radius_sun'] or 'nan')
    o=dict(tic=r['tic'],toi=r['toi'],period_d='%.5f'%b.x[3],K_km_s='%.3f'%X[:,2].mean(),K_err='%.3f'%X[:,2].std(),e='%.3f'%e.mean(),e_err='%.3f'%e.std(),omega_deg='%.0f'%(np.degrees(np.arctan2(b.x[1],b.x[0]))%360),mass_msun='%.4f'%q[1],mass_err='%.4f'%((q[2]-q[0])/2),mass_mjup='%.1f'%(q[1]*1047.57),mass_mjup_err='%.1f'%((q[2]-q[0])/2*1047.57),radius_rjup='%.2f'%(R*9.731),host_mass=r['host_mass_sun'],spectra=k,ground_scatter_km_s='%.2f'%(b.fun[:k]*np.hypot(eg,J)).std(),extra_error_km_s='%.2f'%J.max(),gaia_chi2='%.1f'%(b.fun[k:k+len(t)]**2).sum(),gaia_visits=len(t),gaia_vs_ground_km_s='%.2f'%(b.x[7]-b.x[5])); OUT.append(o); print(*o.values(),flush=True)
  w=csv.DictWriter(open('batch2/masses.csv','w',newline=''),OUT[0],lineterminator='\n'); w.writeheader(); w.writerows(OUT)
