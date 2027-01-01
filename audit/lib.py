import numpy as np,pandas as pd,sys,os; from functools import lru_cache; from scipy.spatial import cKDTree
HERE=os.path.dirname(os.path.abspath(__file__)); B1,B2=2457163,2458930
def XY(a,d): a,d=np.radians(a),np.radians(d); return np.c_[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]
def load():
    p=pd.read_csv(HERE+'/planets.csv',low_memory=False); p=p[p.discoverymethod.notna()]
    c=['target','ra','dec','BJD','RV_mlc_nzp','e_RV_mlc_nzp','RV_drs_nzp','e_RV_drs_nzp','CRX','dLW','Halpha','FWHM_DRS','BIS','RHKp','NaD1']; b=pd.read_csv(HERE+'/HARPS_RVBank_ver02.csv',usecols=c,low_memory=False).dropna(subset=['BJD','ra','dec']); return p,b
def jd(pub,add=1): y,m=int(str(pub)[:4]),int(str(pub)[5:7] or 1) if len(str(pub))>=7 else 12; m=max(m,1); q=pd.Period(year=y,month=m,freq='M')+add; return q.start_time.to_julian_date()
def nightly(g,col='mlc'):
    v,e='RV_%s_nzp'%col,'e_RV_%s_nzp'%col; g=g[(g[v].abs()<9e4)&(g[e]>0)].copy()
    if not len(g): return np.zeros((3,0))
    g=g[g[e]<=5*g[e].median()]; g['n']=np.floor(g.BJD-.7); g['w']=1/g[e]**2; G=g.groupby('n').apply(lambda q:pd.Series(dict(t=(q.BJD*q.w).sum()/q.w.sum(),v=(q[v]*q.w).sum()/q.w.sum(),e=max(q.w.sum()**-.5,.3))),include_groups=False); return G[['t','v','e']].values.T
def kepler(t,P,e,om,tp):
    M=2*np.pi*((t-tp)/P%1); E=M+e*np.sin(M)
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.cos(nu+om)+e*np.cos(om)
def sols(p,pl):   # first published solution with P and K, and the current one
    r=p[p.pl_name==pl]; ok=r[r.pl_orbper.notna()&r.pl_rvamp.notna()].copy(); 
    if not len(ok): return None
    ok['pp']=ok.pl_pubdate.astype(str); first=ok.sort_values('pp').iloc[0]; d=ok[ok.default_flag==1]; cur=d.iloc[0] if len(d) else ok.sort_values('pp').iloc[-1]; return first,cur
def current(p,pl):
    r=p[(p.pl_name==pl)&p.pl_orbper.notna()].copy()
    if not len(r): return None
    d=r[r.default_flag==1]; r['pp']=r.pl_pubdate.astype(str); return d.iloc[0] if len(d) else r.sort_values('pp').iloc[-1]
def cols(t,f,h): x=2*np.pi*np.asarray(f)[...,None]*t; a=[np.sin(x),np.cos(x)]; a+=[np.sin(2*x),np.cos(2*x)] if h else []; return np.stack(a,-1)   # (...,N,k)
def base(t,others,span):
    Z=[]; lab=np.digitize(t,[B1,B2]); keep=np.ones(len(t),bool)
    for k in range(3):
        n=(lab==k).sum()
        if 0<n<4: keep&=lab!=k
    for k in range(3):
        if (lab[keep]==k).any(): Z.append((lab==k)*1.)
    x=(t-t[keep].mean())/max(span,1); Z.append(x); quad=False
    for P,e in others:
        if P>span: quad=True
        else: Z+=list(cols(t,[1/P],e>.2)[0].T)
    if quad: Z.append(x*x)
    return np.array(Z).T,keep
class Fit:
    def __init__(s,t,v,e,others,f0,sf,h):
        s.ok=False; span=np.ptp(t); B,k=base(t,others,span); 
        if k.sum()<12: s.why='fewer than 12 usable nights'; return
        t,v,e,B=t[k],v[k],e[k],B[k]; span=np.ptp(t); hw=max(3*sf,.5/span); g=min(41,2*int(np.ceil(hw*span*10))+1); s.win=np.linspace(-hw,hw,g); s.f0=f0; s.h=h; s.span=span
        for it in range(2):
            npar=B.shape[1]+(4 if h else 2)
            if len(t)<npar+6: s.why='too few nights for the model'; return
            j=0.
            X=np.c_[B,cols(t,[f0],h)[0]]
            def chi(j): w=1/np.sqrt(e*e+j*j); q=np.linalg.lstsq(X*w[:,None],v*w,rcond=None)[0]; r=(v-X@q)*w; return (r@r)/(len(t)-npar),r/w,w
            lo,hi=0.,max(1.,5*np.std(v)+1)
            if chi(0)[0]>1:
                for _ in range(40): mid=(lo+hi)/2; lo,hi=(mid,hi) if chi(mid)[0]>1 else (lo,mid)
                j=(lo+hi)/2
            _,r,w=chi(j); z=abs(r-np.median(r))/(1.4826*np.median(abs(r-np.median(r)))+1e-9); bad=z>8
            if it==0 and bad.any() and bad.sum()<=max(1,.05*len(t)): t,v,e,B=t[~bad],v[~bad],e[~bad],B[~bad]; s.cut=int(bad.sum())
            else: s.cut=getattr(s,'cut',0); break
        s.t,s.w,s.j,s.n,s.npar=t,w,j,len(t),npar; s.Q=np.linalg.qr(B*w[:,None])[0]; s.y=s.proj(v*w); s.rms=np.std(r); s.ok=True
    def proj(s,a): return a-s.Q@(s.Q.T@a)
    def amp(s,F,Y):   # F: (m,) central frequencies, Y: (m,N) or (N,) whitened projected data -> amplitude at the best frequency in the window, its formal error, its frequency
        F=np.atleast_1d(F); best=np.full(len(F),-1.); A=np.zeros(len(F)); S=np.zeros(len(F)); W=np.zeros(len(F)); C=np.zeros((len(F),4 if s.h else 2)); Y=np.broadcast_to(Y,(len(F),s.n))
        for d in s.win:
            f=np.maximum(F+d,1e-6); X=cols(s.t,f,s.h)*s.w[:,None]; X=X-np.einsum('nb,mbk->mnk',s.Q,np.einsum('nb,mnk->mbk',s.Q,X)); M=np.einsum('mnk,mnl->mkl',X,X); M+=np.eye(M.shape[1])*1e-9*np.trace(M,axis1=1,axis2=2)[:,None,None]; b=np.einsum('mnk,mn->mk',X,Y); V=np.linalg.inv(M); q=np.einsum('mkl,ml->mk',V,b); g=np.einsum('mk,mk->m',q,b); a=np.hypot(q[:,0],q[:,1]); u=g>best
            best[u]=g[u]; A[u]=a[u]; W[u]=f[u]; C[u]=q[u]; S[u]=np.sqrt((V[u,0,0]+V[u,1,1])/2)
        s.g=best; return A,S,W,C
    def test(s,K,eK,ecc,om,others,nt=2000,rng=None):
        rng=rng or np.random.default_rng(1); A,S,W,C=s.amp(s.f0,s.y); g0=s.g[0]; s.gain=g0/2; s.A,s.S,s.P=A[0],S[0],1/W[0]
        r=s.y-s.proj((cols(s.t,[W[0]],s.h)[0]@C[0])*s.w); P=1/s.f0; av=[s.f0]+[1/q for q,_ in others]; F=[]
        while len(F)<nt:
            p=P*np.exp(rng.uniform(-np.log(2),np.log(2),nt*2)); f=1/p; k=p<1.2*s.span
            for a in av: k&=abs(f-a)>1/s.span
            F+=list(f[k]); 
            if k.mean()<.01: s.why='no free trial periods'; return None
        F=np.array(F[:nt]); s.amp(F,s.y); s.p0=np.mean(s.g>=g0); A0,S0,_,_=s.amp(F,r); Ks=np.abs(rng.normal(K,eK,nt)); I=np.array([s.proj(k*kepler(s.t,1/f,ecc,om,rng.random()/f)*s.w) for k,f in zip(Ks,F)]); A1,_,_,_=s.amp(F,r+I)
        s.p1=np.mean(A1<=s.A); s.samp=s.S/np.median(S0); s.h1=np.median(A1); s.h0=np.quantile(A0,.95)
        v='PERSISTS' if s.p0<=.001 and s.p1>.001 else 'FADED' if s.p1<=.001 and s.p0>.01 else 'CHANGED' if s.p0<=.001 and s.p1<=.001 else 'UNDECIDED'
        if s.samp>1.5: v='UNDECIDED'
        if v in('FADED','CHANGED') and s.h1<=s.h0: v='UNDECIDED'
        s.v=v; return v
