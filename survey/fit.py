"""Weigh the companion of each TESS signal from ground velocities alone.   python3 survey/fit.py <velocities.csv> <targets.csv> <out.csv> [number of wrong periods]
The TESS period and mid-dip time are fixed (their errors are carried along). Fitted: K, eccentricity and direction, one velocity offset per instrument, and extra scatter per instrument. The rules are in RULES.md."""
import csv,sys,zlib; sys.path.insert(0,'code'); import numpy as np; from orbit import basis,companion_mass
Eg,Wg=[a.ravel() for a in np.meshgrid(np.arange(.1,.71,.1),np.radians(np.arange(0,360,30)),indexing='ij')]; Eg,Wg=np.r_[0,Eg][:,None],np.r_[0,Wg][:,None]
LPR=np.log((1-Eg[:,0])**2.03/(1/3.03)); LPR-=LPR[0]        # prior on eccentricity: beta(1, 3.03), close to the known planets (Kipping 2013)
J=dict(HARPS=np.r_[.001,.002,.004,.007,.012,.02,.035,.06,.1,.2,.5,1.5],FEROS=np.r_[.005,.03,.05,.08,.12,.18,.27,.4,.7,1.5])
def prep(rows,trend=None):
    """rows: dicts with instrument, bjd_tdb, velocity_km_s, error_km_s. One group per instrument; HARPS before and after its June 2015 fibre change count as two."""
    t=np.array([float(r['bjd_tdb']) for r in rows]); v=np.array([float(r['velocity_km_s']) for r in rows]); s=np.array([float(r['error']) for r in rows]); ins=np.array([r['instrument'] for r in rows]); g=np.where((ins=='HARPS')&(t<2457175),'HARPS-old',ins); keep=np.ones(len(t),bool)
    for x in np.unique(g):
        k=g==x; m=np.median(v[k]); keep[k]=abs(v[k]-m)<max(10*1.4826*np.median(abs(v[k]-m)),30) if k.sum()>4 else True
        if k.sum()<2: keep[k]=False
    t,v,s,ins,g=t[keep],v[keep],s[keep],ins[keep],g[keep]; return t,v,s,ins,g
def marg(t,v,s,ins,g,B,trend,extra=None):
    """Log likelihood (offsets, trend and K integrated out or maximised) for every row of B (shape m x n), at the best extra scatter. Returns score, K, error of K, jitters."""
    U=np.array([(g==x)*1. for x in np.unique(g)]+([(t-t.mean())/max(np.ptp(t),1)] if trend else [])+([] if extra is None else list(extra))); names=list(np.unique(ins)); grids=[J[x] for x in names]; best=None
    def at(j):
        w=1/(s**2+sum(((ins==x)*q)**2 for x,q in zip(names,j))); L=np.linalg.cholesky((U*w)@U.T); Q=np.linalg.solve(L,U); r=v-((Q*w)@v)@Q; l0=.5*np.log(w).sum()-.5*(w*r*r).sum(); return w,Q,r,l0
    def pl(j):
        w,Q,r,l0=at(j); Bp=B-(B*w)@Q.T@Q; xx=(Bp*Bp*w).sum(1); K=np.maximum((Bp*w)@r/np.maximum(xx,1e-12),0)*(xx>1e-9*w.sum()); return l0,l0+.5*K*K*xx,K,xx
    G=np.stack(np.meshgrid(*grids,indexing='ij'),-1).reshape(-1,len(names)); l0=np.full(len(G),-np.inf); l1=np.full(len(B),-np.inf); K=np.zeros(len(B)); X=np.ones(len(B)); jb=np.zeros(len(B),int)
    for i,j in enumerate(G):
        a,b,c,d=pl(j); l0[i]=a; m=b>l1; l1[m],K[m],X[m],jb[m]=b[m],c[m],d[m],i
    return l0.max(),l1,K,1/np.sqrt(np.maximum(X,1e-12)),G[jb]
def score(D,P,T0,trend,extra=None):
    """2 x log-likelihood gain of the best orbit (with the eccentricity prior) over no planet"""
    t,v,s,ins,g=D; l0,l1,K,e,j=marg(*D,basis(((t-T0)/P)[None,:],Eg,Wg),trend,extra); q=l1+LPR; i=int(np.argmax(q)); return 2*(q[i]-l0),i,K,e,q,l1,j
def pick_trend(D): 
    t=D[0]; B=np.zeros((1,len(t))); a=marg(*D,B,False)[0]
    return len(t)>=8 and np.ptp(t)>20 and 2*(marg(*D,B,True)[0]-a)>12
def star(rows,sig,others=(),nwrong=10000,seed=0):
    D=prep(rows); t,v,s,ins,g=D; P,T0=float(sig['period_d']),float(sig['mid_time_bjd']); sP=float(sig['period_err_d'] or 0) or 1e-5*P; sT=float(sig['mid_time_err_d'] or 0) or .005; n=len(t); o=dict(tic=sig['tic'],signal=sig['signal'],spectra=n,nights=len(np.unique(np.floor(t+.1))),period_d='%.5f'%P)
    k=n-len(np.unique(g))
    if k<5: return dict(o,verdict='too few spectra')
    rng=np.random.default_rng([seed,zlib.crc32(sig['signal'].encode())]); tr=pick_trend(D); ex=[f(2*np.pi*(t-float(q['mid_time_bjd']))/float(q['period_d'])) for q in others for f in(np.sin,)] or None
    if ex and k-len(ex)<5: ex=None
    # carry the errors of period and dip time: shift the phase within +-2.5 sigma
    drift=np.hypot(sT,sP*np.median(abs(t-T0))/P); zs=np.linspace(-2.5,2.5,11) if drift/P>.002 else [0.]; R=[]
    for z in zs: x=score(D,P,T0+z*drift,tr,ex); R.append((x[0]-z*z,z,x))
    S,z,(sc,i,K,eK,q,l1,jit)=max(R,key=lambda a:a[0])
    # K: average over eccentricity, direction and phase shift, weighted by how well each fits
    LP=np.concatenate([a[2][4]-a[1]**2/2 for a in R]); KK=np.concatenate([a[2][2] for a in R]); EE=np.concatenate([a[2][3] for a in R]); ec=np.tile(Eg[:,0],len(R)); wt=np.log(EE)+LP; p=np.exp(wt-wt.max()); p/=p.sum(); c=rng.choice(len(p),20000,p=p); dr=KK[c]+EE[c]*rng.standard_normal(20000)*np.sqrt(max(k/(k-2),1)); neg=(dr<0).mean(); dr=abs(dr)
    M=float(sig['host_mass_sun'] or 1); sM=float(sig.get('host_mass_err_sun') or .07*M); ms=companion_mass(P,dr,rng.normal(M,sM,20000).clip(.1),ec[c])*317.83*1047.57; Kq=np.percentile(dr,[16,50,84,95])*1000; mq=np.percentile(ms,[16,50,84,95])
    # wrong periods and phases, 0.5 to 100 days, never within 2% of the true one or of its simple multiples
    W=[]; tm=t.mean()
    while len(W)<nwrong:
        a=np.exp(rng.uniform(np.log(.5),np.log(100)))
        if min(abs(a/P/x-1) for x in(1,2,.5,3,1/3))>.02: W.append((a,tm+rng.uniform()*a))
    ws=np.array([score(D,a,b,tr,ex)[0] for a,b in W[:1000]])
    if (ws>=S).sum()<=2: ws=np.r_[ws,[score(D,a,b,tr,ex)[0] for a,b in W[1000:]]]
    fap=(1+(ws>=S).sum())/(len(ws)+1)
    kc=K[0]; sg=K[i]/eK[i]; line={}
    for nm in('bisector','line_width'):
        y={r['bjd_tdb']:r for r in rows}; b=np.array([float(y[x][nm]) if (x:='%.6f'%tt) in y and y[x][nm] else np.nan for tt in t]); m=np.isfinite(b)&(g==max(set(g),key=list(g).count))
        if m.sum()>=6: from scipy.stats import spearmanr; rr=spearmanr(b[m],v[m]); line[nm]=(rr[0],rr[1])
    f=lambda nm:('%.2f'%line[nm][0],'%.4f'%line[nm][1]) if nm in line else ('','')
    det=sg>=5 and fap<=.001; hint=not det and sg>=3 and fap<=.01; bad=det and any(nm in line and line[nm][1]<.001 for nm in('bisector','line_width'))
    return dict(o,trend=int(tr),phase_shift_sigma=round(float(z),1),score='%.1f'%S,wrong_period_rate='%.4f'%fap,K_m_s='%.1f'%(K[i]*1000),K_err='%.1f'%(eK[i]*1000),K_sigma='%.1f'%sg,K_circular='%.1f'%(kc*1000),e=round(float(Eg[i,0]),1),w=int(round(np.degrees(Wg[i,0]))),K_lo68='%.1f'%Kq[0],K_median='%.1f'%Kq[1],K_hi68='%.1f'%Kq[2],K_upper95='%.1f'%Kq[3],mass_earth_lo68='%.1f'%mq[0],mass_earth_median='%.1f'%mq[1],mass_earth_hi68='%.1f'%mq[2],mass_earth_upper95='%.1f'%mq[3],extra_scatter_m_s='/'.join('%.0f'%(1000*x) for x in np.atleast_1d(jit[i])),bisector_r=f('bisector')[0],bisector_p=f('bisector')[1],width_r=f('line_width')[0],width_p=f('line_width')[1],verdict='moves, but the line shape moves too' if bad else 'detected' if det else 'hint' if hint else 'not detected')
if __name__=='__main__':
    from multiprocessing import Pool; import collections as C; rd=lambda p:list(csv.DictReader(open(p))); G=C.defaultdict(list); S=rd(sys.argv[2]); N=int(sys.argv[4]) if len(sys.argv)>4 else 10000
    for r in rd(sys.argv[1]):
        if r['usable']=='1': G[r['tic']].append(r)
    todo=[(G[s['tic']],s,[q for q in S if q['tic']==s['tic'] and q['signal']!=s['signal']],N) for s in S if s['tic'] in G]
    with Pool(4) as p: out=p.starmap(star,todo)
    keys=max(out,key=len); w=csv.DictWriter(open(sys.argv[3],'w',newline=''),keys,lineterminator='\n',restval=''); w.writeheader(); w.writerows(out)
    for o in out: print(o['tic'],o['signal'],'n',o['spectra'],'P',o['period_d'],*[f"{k} {o[k]}" for k in('K_m_s','K_err','K_sigma','wrong_period_rate','e','K_upper95','mass_earth_median','extra_scatter_m_s','bisector_p') if k in o],'|',o['verdict'])
