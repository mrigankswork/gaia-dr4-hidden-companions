# frozen test of PLAN.md. usage: test.py gaia_id dace_name [nshuf] [nphase]
import sys,os,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from scipy.optimize import minimize
from astropy.time import Time; import astropy.units as u
from astropy.coordinates import SkyCoord,EarthLocation
gid,name=sys.argv[1:3]; NS=int(sys.argv[3]) if len(sys.argv)>3 else 200; NP=int(sys.argv[4]) if len(sys.argv)>4 else 200
rng=np.random.default_rng(7); SC=os.environ['EXO_DATA_ROOT'] # folder that holds prior/exo/post/DR4-<id>.parquet (Exopost's sampled orbits)
c=pd.read_csv('../exo_match.csv',dtype={'gaia_dr4_id':str}).set_index('gaia_dr4_id').loc[gid]
SRC=pd.read_csv('src.csv',dtype={'source_id':str}).set_index('source_id') if os.path.exists('src.csv') else None
L=[]
f='rv/CORALIE_%s.csv'%gid
if os.path.exists(f):
    d=pd.read_csv(f).dropna(subset=['rv','e']); d=d[~d.mjd.between(60490.4,60492.9)&~d.mjd.between(60605.0,60605.9)]
    d['ins']=np.select([d.mjd<54252,d.mjd<56972,d.mjd<60380],['C98','C07','C14'],'C24'); d['v']=d.rv*1e3; d['s']=d.e*1e3; d['t']=d.bjd-2400000
    if SRC is not None and gid in SRC.index:
        r=SRC.loc[gid]; loc=EarthLocation.from_geodetic(-70.7322*u.deg,-29.2594*u.deg,2375*u.m); T=Time(d.mjd+d.exptime/172800,format='mjd',scale='utc',location=loc)
        s=SkyCoord(r.ra*u.deg,r.dec*u.deg,pm_ra_cosdec=r.pmra*u.mas/u.yr,pm_dec=r.pmdec*u.mas/u.yr,distance=1e3/r.parallax*u.pc,radial_velocity=0*u.km/u.s,obstime=Time(2017.5,format='jyear')).apply_space_motion(new_obstime=T)
        b=np.array([x.radial_velocity_correction(obstime=t).to_value(u.km/u.s) for x,t in zip(SkyCoord(s.ra,s.dec),T)]); d['db']=(d.berv-b)*1e3
        q=d.db-d.db.median(); print('BERV check: header minus astropy median %.1f, spread %.2f, worst %.1f m/s'%(d.db.median(),q.std(),abs(q).max())); fix=abs(q)>2; d.loc[fix,'v']-=q[fix]; print('   corrected nights:',int(fix.sum()))
    L.append(d[['ins','t','v','s','fwhm','bis','con']].assign(fwhm=d.fwhm*1e3,bis=d.bis*1e3))
f='rv/%s.csv'%name
if os.path.exists(f):
    d=pd.read_csv(f); d=d[d.instrument_name.isin(['HARPS03','HARPS15','ESPRESSO18','ESPRESSO19','NIRPS'])]
    if len(d): L.append(pd.DataFrame(dict(ins=d.instrument_name,t=d.rjd,v=d.rv,s=d.rv_err,fwhm=d.ccf_fwhm,bis=d.ccf_bispan,con=d.ccf_contrast)))
D=pd.concat(L); D=D[(D.s>0)&(D.s<20)&np.isfinite(D.v)]; D=D[D.s<5*D.groupby('ins').s.transform('median')]; D['night']=np.floor(D.t-.2)
D['w']=1/D.s**2
def nm(g): w=g.w/g.w.sum(); return pd.Series(dict(t=(g.t*w).sum(),v=(g.v*w).sum(),s=g.w.sum()**-.5,fwhm=(g.fwhm*w).sum(),bis=(g.bis*w).sum(),con=(g.con*w).sum(),n=len(g)))
N=D.groupby(['ins','night']).apply(nm,include_groups=False).reset_index()
m=N.groupby('ins').v.transform('median'); mad=1.4826*(N.v-m).abs().groupby(N.ins).transform('median'); N['bad0']=(N.v-m).abs()>np.maximum(15*mad,300) # gross errors only, before the orbit
N=N[~N.bad0].copy(); N=N[N.groupby('ins').v.transform('size')>=3].sort_values('t').reset_index(drop=True)
def setup(N):
    I=sorted(N.ins.unique()); Z=np.array([(N.ins==i).values*1. for i in I]).T; return I,Z
def kep(M,e):
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(40): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
# linear solve with zero points having wide priors; jitter per instrument profiled on a shared scale grid
def lin(A,v,w):
    Aw=A*w[:,None]; G=Aw.T@A+1e-9*np.eye(A.shape[1]); x=np.linalg.solve(G,Aw.T@v); r=v-A@x; return x,(w*r*r).sum()
def jitfit(N,I,A,base=None):
    # iterate per-instrument jitter by ML
    v=N.v.values; s2=N.s.values**2; j2=np.full(len(I),4.); k=np.array([I.index(i) for i in N.ins])
    f=lambda lj:(lambda w:-.5*(lin(A,v,w)[1]-np.log(w).sum()))(1/(s2+np.exp(2*np.clip(lj,-1,5))[k]))
    o=minimize(lambda l:-f(l)+.5*((l-1.1)**2/1.5**2).sum(),np.full(len(I),1.5),method='Nelder-Mead',options=dict(maxiter=300*len(I),xatol=.02,fatol=.02)); return o.x,f(o.x)
def scan(t,v,w,Z,P):
    # circular + first harmonic proxy for eccentric: 4 harmonic terms
    x0,c0=lin(Z,v,w); out=np.empty(len(P))
    for n,p in enumerate(P):
        a=2*np.pi*t/p; out[n]=.5*(c0-lin(np.c_[Z,np.cos(a),np.sin(a)],v,w)[1])
    return out
def orbit(N,I,Z,lj,P0s):
    t,v=N.t.values,N.v.values; k=np.array([I.index(i) for i in N.ins]); w=1/(N.s.values**2+np.exp(2*lj)[k]); best=None; t0=t.mean()
    def g(p):
        P=np.exp(p[0]); h,q=p[1:3]; e=np.hypot(h,q)
        if e>=.9 or not 100<=P<=15000: return 1e9
        f=kep(2*np.pi*(t-t0)/P-p[3],e); return lin(np.c_[Z,np.cos(f),np.sin(f)],v,w)[1]+2*(e/.5)**2*.5
    for P0 in P0s:
        for h in((.05,0),(-.3,.3),(.3,-.3)):
            for M in(0,2.1,4.2):
                o=minimize(g,[np.log(P0),*h,M],method='Nelder-Mead',options=dict(maxiter=500,xatol=1e-3,fatol=1e-2))
                if best is None or o.fun<best.fun: best=o
    p=best.x; e=np.hypot(p[1],p[2]); f=kep(2*np.pi*(t-t0)/np.exp(p[0])-p[3],e); A=np.c_[Z,np.cos(f),np.sin(f)]; x,_=lin(A,v,w); return dict(P=np.exp(p[0]),e=e,K=np.hypot(*x[-2:]),A=A,x=x,mod=A[:,-2:]@x[-2:],p=p)
Pg=np.exp(np.linspace(np.log(100),np.log(15000),500))
def full(N):
    I,Z=setup(N); lj0,l0=jitfit(N,I,Z); k=np.array([I.index(i) for i in N.ins]); w=1/(N.s.values**2+np.exp(2*lj0)[k]); s=scan(N.t.values,N.v.values,w,Z,Pg)
    pk=[i for i in range(len(Pg)) if s[i]==s[max(0,i-12):i+13].max()]; pk=sorted(pk,key=lambda i:-s[i])[:4]
    O=orbit(N,I,Z,lj0,Pg[pk]); lj,l1=jitfit(N,I,O['A']); O2=orbit(N,I,Z,lj,[O['P']]); lj2,l2=jitfit(N,I,O2['A'])
    if l2>=l1: O,lj,l1=O2,lj2,l2
    return I,Z,lj0,l0,O,lj,l1,s
I,Z,lj0,l0,O,lj,l1,s=full(N)
res=N.v-O['A']@O['x']; mad=1.4826*res.abs().groupby(N.ins).transform('median'); sig=np.sqrt(N.s**2+np.maximum(mad,1)**2); bad=res.abs()>5*sig
if bad.any(): print('dropped',bad.sum(),'nights over 5 sigma:',[(a,round(b),round(r)) for a,b,r in zip(N.ins[bad],N.t[bad],res[bad])]); N=N[~bad]; N=N[N.groupby('ins').v.transform('size')>=3].reset_index(drop=True); I,Z,lj0,l0,O,lj,l1,s=full(N)
tt=(N.t.values-N.t.mean())/1000; ll=jitfit(N,I,np.c_[Z,tt])[1]; lq=jitfit(N,I,np.c_[Z,tt,tt**2])[1]
print('%s nights %d %s span %.1f yr'%(name,len(N),dict(N.groupby('ins').size()),(N.t.max()-N.t.min())/365.25)); print('A: orbit alone P %.0f d e %.2f K %.1f m/s | ln gain over zero points %.1f, over line %.1f, over parabola %.1f | rms %.1f -> %.1f | jitter %s'%(O['P'],O['e'],O['K'],l1-l0,l1-ll,l1-lq,np.std(N.v-Z@lin(Z,N.v.values,1/N.s.values**2)[0]),np.std(N.v-O['A']@O['x']),dict(zip(I,np.exp(lj).round(1)))))
# shuffles use the linear scan statistic (circular) for data and copies alike
k=np.array([I.index(i) for i in N.ins]); w=1/(N.s.values**2+np.exp(2*lj0)[k]); top=s.max(); G=[]
for _ in range(NS):
    v=N.v.values.copy(); w2=w.copy()
    for i in range(len(I)): j=np.where(k==i)[0]; q=rng.permutation(j); v[j]=N.v.values[q]; w2[j]=w[q]
    G.append(scan(N.t.values,v,w2,Z,Pg).max())
G=np.array(G); print('   circular scan top %.1f at %.0f d; %d shuffles: best %.1f, share as good %.3f'%(top,Pg[s.argmax()],NS,G.max() if NS else 0,(G>=top).mean() if NS else np.nan))
# B (amendment 1)
d=pd.read_parquet(SC+'/prior/exo/post/DR4-%s.parquet'%gid); W0=d['__weight'].values; w=1/(N.s.values**2+np.exp(2*lj)[k]); T0=57900.; n=256
def feat(P,e,M0,om,K): # M0 mean anomaly at T0 (MJD); first harmonic of K[cos(f+om)+e cos om]
    th=2*np.pi*np.arange(n)/n; f=kep(M0[:,None]+th[None],np.broadcast_to(e[:,None],(len(P),n))); y=K[:,None]*np.cos(f+om[:,None]); c=(y*np.cos(th)).mean(1)*2; q=(y*np.sin(th)).mean(1)*2
    return np.c_[np.log(P),np.arctan2(-q,c),np.log(np.hypot(c,q))]
F=[];FW=[]
for b in 'bcd':
    a=(d[b+'_planet_present']==1)&(d[b+'_mass']<80); x=d[a]
    if not len(x): continue
    P=x[b+'_P'].values*365.25; e=x[b+'_e'].values; K=28.4329*x[b+'_mass']*np.sin(x[b+'_i'])/np.sqrt(1-x[b+'_e']**2)/np.sqrt((x.M_pri+x[b+'_mass']/1047.57)*x[b+'_a'])
    F.append(feat(P,e,2*np.pi*(T0-x[b+'_tp'].values)/P,x[b+'_omega'].values+np.pi,K.values)); FW.append(W0[a.values])
F=np.concatenate(F); FW=np.concatenate(FW)/W0.sum()
p=O['p']; t0=N.t.values.mean(); P=np.exp(p[0]); M0=2*np.pi*(T0+.5-t0)/P-p[3]; A1,B1=O['x'][-2:] # v=A1 cos f + B1 sin f = K cos(f+om)
V=feat(np.array([P]),np.array([O['e']]),np.array([M0]),np.array([np.arctan2(-B1,A1)]),np.array([O['K']]))[0]
# errors of the velocity orbit from a local quadratic fit (bootstrap of residuals, 25 copies)
S=[]; r0=N.v.values-O['A']@O['x']
for _ in range(25):
    N2=N.copy(); v=O['A']@O['x']+r0*rng.choice([-1,1],len(N)); N2['v']=v; o=orbit(N2,I,Z,lj,[P]) if False else None
    g=lambda q:(lambda e,f:lin(np.c_[Z,np.cos(f),np.sin(f)],v,w)[1] if e<.92 else 1e12)(np.hypot(q[1],q[2]),kep(2*np.pi*(N.t.values-t0)/np.exp(q[0])-q[3],min(np.hypot(q[1],q[2]),.92)))
    q=minimize(g,p,method='Nelder-Mead',options=dict(maxiter=400,xatol=1e-4,fatol=1e-2)).x; e=min(np.hypot(q[1],q[2]),.92); f=kep(2*np.pi*(N.t.values-t0)/np.exp(q[0])-q[3],e); x,_=lin(np.c_[Z,np.cos(f),np.sin(f)],v,w)
    S.append(feat(np.array([np.exp(q[0])]),np.array([e]),np.array([2*np.pi*(T0+.5-t0)/np.exp(q[0])-q[3]]),np.array([np.arctan2(-x[-1],x[-2])]),np.array([np.hypot(*x[-2:])]))[0])
S=np.array(S); dl=S-V; dl[:,1]=(dl[:,1]+np.pi)%(2*np.pi)-np.pi; eV=np.sqrt((dl**2).mean(0)); H=np.sqrt(np.array([.06,.2,.15])**2+eV**2)
lpi=-np.log(np.log(150.))-np.log(2*np.pi)-np.log(np.log(300.))
def lB(U):
    o=np.empty(len(U))
    for i in range(0,len(U),200):
        D3=U[i:i+200,None]-F[None]; D3[...,1]=(D3[...,1]+np.pi)%(2*np.pi)-np.pi; o[i:i+200]=np.log((np.exp(-.5*((D3/H)**2).sum(-1))*FW).sum(1)/np.prod(H*np.sqrt(2*np.pi))+1e-300)-lpi
    return o
B=lB(V[None])[0]; U=np.c_[rng.uniform(np.log(100),np.log(15000),20000),rng.uniform(-np.pi,np.pi,20000),rng.uniform(0,np.log(300),20000)]; Bs=lB(U); pc=(Bs>=B).mean()
qq=lambda x:np.interp([.025,.16,.5,.84,.975],np.cumsum(FW[np.argsort(x)])/FW.sum(),np.sort(x)); print('B: score %.2f (normalised ln odds %.2f); unrelated orbits as good %.4f'%(B,B-np.log(FW.sum()),pc)); print('   period: speeds %.0f +- %.0f%%, Gaia %s'%(P,100*eV[0],np.exp(qq(F[:,0])).round(0))); print('   swing : speeds %.1f +- %.0f%%, Gaia %s'%(np.exp(V[2]),100*eV[2],np.exp(qq(F[:,2])).round(1)))
m=abs(F[:,0]-V[0])<.15; h=np.histogram(F[m,1],np.linspace(-np.pi,np.pi,13),weights=FW[m])[0]; print('   phase : speeds %.2f +- %.2f rad; Gaia near that period (weight %.2f): %s'%(V[1],eV[1],FW[m].sum(),(h/max(h.sum(),1e-9)).round(2)))
# C
def dm(x): return x-pd.Series(x).groupby(N.ins).transform('median').values
ok=np.isfinite(N.fwhm)&np.isfinite(N.bis); c1=np.corrcoef(dm(N.v.values)[ok],dm(N.fwhm.values)[ok])[0,1]; c2=np.corrcoef(dm(N.v.values)[ok],dm(N.bis.values)[ok])[0,1]; c3=np.corrcoef(dm(N.v.values)[ok],dm(N.con.values)[ok])[0,1]
F=np.c_[dm(N.fwhm.values)/10,dm(N.bis.values)/10]; A=np.c_[O['A'],F]; x,_=lin(A,N.v.values,w); n=O['A'].shape[1]; K2=np.hypot(*x[n-2:n]); print('C: K with line shape %.1f (was %.1f, change %.0f%%); r with FWHM %.2f, bisector %.2f, contrast %.2f'%(K2,O['K'],100*(K2/O['K']-1),c1,c2,c3))
passA=(G>=top).mean()<.01 if NS else None; passB=B>=3 and pc<.01; passC=abs(K2/O['K']-1)<.3 and max(abs(c1),abs(c2))<=.5
print('VERDICT A %s B %s C %s => %s'%(passA,passB,passC,'PASS' if passA and passB and passC else '-'))
# second search (amendment 2): lead only
def second():
    i2=[i for i in range(len(I)) if (k==i).sum()>=3]; v=N.v.values; w=1/(N.s.values**2+np.exp(2*lj)[k]); base=np.c_[O['A'],tt]; P2=np.exp(np.linspace(np.log(15),np.log(4000),3000)); s2=scan(N.t.values,v,w,base,P2); x,_=lin(base,v,w); fit=base@x; r=v-fit; M=[]
    for _ in range(40):
        u=fit.copy()
        for i in range(len(I)): j=np.where(k==i)[0]; u[j]+=r[rng.permutation(j)]
        M.append(scan(N.t.values,u,w,base,P2).max())
    pk=sorted([i for i in range(3,len(P2)-3) if s2[i]==s2[max(0,i-40):i+41].max()],key=lambda i:-s2[i])[:4]; o=[]
    for q in('fwhm','bis','con'):
        y=N[q].values.astype(float); g=np.isfinite(y)
        if g.sum()<10: continue
        y=np.where(g,y,np.nanmedian(y)); e=1.4826*np.median(abs(y-np.median(y)))+1e-9; z=scan(N.t.values,y,np.full(len(y),1/e**2),np.c_[Z,tt],P2[::2]); j=abs(np.log(P2[::2]/P2[pk[0]]))<.05; o.append('%s %.1f'%(q,z[j].max()))
    print('SECOND: '+', '.join('%.1f d gain %.1f'%(P2[i],s2[i]) for i in pk)+' | shuffles best %.1f | line shape at top period: %s%s'%(max(M),' '.join(o),'   <<< LEAD' if s2[pk[0]]>=20 and s2[pk[0]]>max(M) else ''))
if len(N)>=14: second()
N['model']=O['mod']; N['z']=(Z@O['x'][:Z.shape[1]]); N['jit']=np.exp(lj)[k]; N.to_csv('out/%s.csv'%name,index=False)
