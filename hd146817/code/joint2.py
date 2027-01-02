"""two dark companions: velocities (HARPS, CORALIE, optionally NIRPS) + Gaia DR4 single-visit positions + Hipparcos 1991 position and motion. Batched likelihood, differential-evolution Markov chains.
parameters: 7 per companion (lnP, sqrt(e)sin w, sqrt(e)cos w, phase, ln m[MJ], cos i, node), M1, ln jitter per velocity set, ln jitter positions. star position/motion/parallax and velocity offsets marginalised.
usage: joint2.py tag ncomp seed [nohip] [nirps] [nocor] [norv] [trend] [ns=..]"""
import sys,time,numpy as np,pandas as pd,ea
AU=1.495978707e11; GM=1.32712440018e20; MJ=1/1047.5655; J0=2457936.875; D=2*np.pi
def kepler(M,e):
    M=(M+np.pi)%D-np.pi; E=M+e*np.sin(M)
    for _ in range(12): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
class F2:
    def __init__(s,src='2884087104955208064',M1=.831,eM1=.04,nc=2,opt=(),star='HD40503',hip=(89.36997854231046,-37.848405281993536,-111.16,76.99,.66,.72,.79,.83),Pmin=1400.,Pmax=60000.,P0=None,vr=None,hg=None,Pin=None):
        s.P0=P0
        s.nc,s.M1,s.eM1,s.opt=nc,M1,eM1,opt; n=pd.read_csv(f'rv/clean_{star}.csv')[['t','v','e','g']] if star else pd.DataFrame(dict(t=[J0],v=[0.],e=[1.],g=['X']))
        if 'nocor' not in opt and star=='HD40503': d=pd.read_csv('rv/dace_ts_HD40503.csv'); d=d[d.instrument_name.str.startswith('COR')&d.is_latest_drs&d.drs_qc]; n=pd.concat([n,pd.DataFrame(dict(t=d.rjd+2400000.,v=d.rv,e=d.rv_err,g=d.instrument_name.str.replace('CORALIE','C')))])
        if 'nirps' in opt: d=pd.read_csv('rv/N_own.csv'); n=pd.concat([n,pd.DataFrame(dict(t=d.t,v=d.v,e=d.e,g='N'))])
        if 'noharps' in opt: n=n[~n.g.str.startswith('H')]
        s.n=n; s.t,s.v,s.e=[n[x].values.astype(float) for x in 'tve']; s.g=n.g.values.astype(str); s.U=np.unique(s.g); s.iu=np.searchsorted(s.U,s.g); s.v=s.v-np.array([np.median(s.v[s.g==x]) for x in s.g]); s.nj=len(s.U); G=(s.g[:,None]==s.U[None]).astype(float); s.Bv=np.c_[G,(s.t-J0)/3652.5] if 'trend' in opt else G; s.Sv=np.r_[np.full(s.nj,1000.),[300.]*('trend' in opt)]
        o=ea.load(src); s.ta=np.array([x[0]*365.25+x[6] for x in o]); psi=np.radians([x[1] for x in o]); pf=np.array([x[2] for x in o]); y=np.array([np.average(x[3],weights=1/x[4]**2) for x in o]); s.ea=np.array([max(x[5],np.std(x[3])/np.sqrt(len(x[3]))) for x in o]); s.sp,s.cp=np.sin(psi),np.cos(psi); yr=s.ta/365.25
        ac=1 if 'acc' in opt else 0; s.A=np.c_[s.sp,s.cp,yr*s.sp,yr*s.cp,pf,*[yr**2*q for q in(s.sp,s.cp)][:2*ac]]; W=1/np.sqrt(s.ea**2+.05**2); c=np.linalg.lstsq(s.A*W[:,None],y*W,rcond=None)[0]; s.plx=c[4]; s.c5=c; per=-2*1.0227e-9*(8.21 if vr is None else vr)*c[4]*c[2:4]; s.per=per; y=y-(per[0]*s.sp+per[1]*s.cp)*yr**2/2; s.y=y-s.A@c; s.hip='nohip' not in opt and not ac
        if s.hip:
            r0,d0=map(np.radians,(o[0][9],o[0][10])); r,d=np.radians(hip[0]),np.radians(hip[1]); den=np.sin(d)*np.sin(d0)+np.cos(d)*np.cos(d0)*np.cos(r-r0); H=np.array([np.cos(d)*np.sin(r-r0),np.sin(d)*np.cos(d0)-np.cos(d)*np.sin(d0)*np.cos(r-r0)])/den*206264806.247; T=1991.25-2017.5
            s.Ah=np.array([[1,0,T,0,0],[0,1,0,T,0],[0,0,1,0,0],[0,0,0,1,0.]]); s.yh=np.r_[H,hip[2],hip[3]]-s.Ah@c-np.r_[per*T*T/2,per*T]; s.eh=np.hypot([hip[4],hip[5],hip[6],hip[7]],[.7,.7,.3,.3]); s.th=np.array([T*365.25])
            if 'hgca' in opt: # Brandt 2021 mean motion 1991-2016 brought into the DR4 frame (rotation measured by H. Baacke), no extra inflation of the position
                mean=np.array([-112.190-.0205,77.114-.0076]); X=c[:2]+c[2:4]*(-1.5); s.yh[:2]=X+mean*(1991.25-2016.0)-s.Ah[:2]@c-(per*T*T/2); s.eh[:2]=np.array([.028,.030])*24.75
            if hg is not None: # calibrated mean motion (DR4 frame) instead of the raw Hipparcos position
                X=c[:2]+c[2:4]*(-1.5); s.yh[:2]=X+np.array(hg[:2])*(1991.25-2016.0)-s.Ah[:2]@c-(per*T*T/2); s.eh[:2]=np.array(hg[2:4])*24.75
            if 'hip3x' in opt: s.eh[:2]*=3
            if 'nohpm' in opt: s.eh[2:]=50.
        s.lb=(np.log(300),np.log(Pmin)); s.ub=(np.log(1400),np.log(Pmax))
        if P0=='wide': s.lb=(np.log(Pmin),); s.ub=(np.log(Pmax),)
        if Pin: s.Pin=Pin; s.lb=(np.log(Pin/1.4),np.log(max(Pmin,Pin*1.6))); s.ub=(np.log(Pin*1.4),np.log(Pmax))
        if 'inner' in opt: s.lb=(np.log(300),np.log(20)); s.ub=(np.log(1400),np.log(700))
        s.nd=7*nc+1+s.nj+1; s.npar=s.nd
    def el(s,X,k):
        q=X[:,7*k:7*k+7]; M1=X[:,7*s.nc]; P=np.exp(q[:,0]); e=q[:,1]**2+q[:,2]**2; w=np.arctan2(q[:,1],q[:,2]); m=np.exp(q[:,4])*MJ; a=((P*86400)**2*GM*(M1+m)/(4*np.pi**2))**(1/3); a1=a*m/(M1+m); ci=q[:,5]; si=np.sqrt(np.clip(1-ci**2,0,1)); K=D*a1*si/(P*86400*np.sqrt(np.clip(1-e*e,1e-9,1))); return P,e,w,q[:,3]*P,m,a1/AU,ci,si,K,q[:,6],a/AU
    def sky(s,E_,t):
        P,e,w,T,m,a1,ci,si,K,O,a=[x[:,None] for x in E_]; E=kepler(D*(t[None]-T)/P,e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); A=a1*s.plx; cw,sw,cO,sO=np.cos(w),np.sin(w),np.cos(O),np.sin(O)
        N=A*((cw*cO-sw*sO*ci)*X+(-sw*cO-cw*sO*ci)*Y); Ea=A*((cw*sO+sw*cO*ci)*X+(-sw*sO+cw*cO*ci)*Y); return Ea,N
    def rv(s,E_,t):
        P,e,w,T,m,a1,ci,si,K,O,a=[x[:,None] for x in E_]; E=kepler(D*(t[None]-J0-T)/P,e); cn=(np.cos(E)-e)/(1-e*np.cos(E)); sn=np.sqrt(1-e*e)*np.sin(E)/(1-e*np.cos(E)); return K*(np.cos(w)*cn-np.sin(w)*sn+e*np.cos(w))
    @staticmethod
    def marg(r,B,s2,S):
        w=1/s2; H=np.einsum('ni,bn,nj->bij',B,w,B,optimize=True)+np.diag(1/S**2)[None]; b=np.einsum('ni,bn->bi',B,r*w); L=np.linalg.cholesky(H); z=np.linalg.solve(L,b[...,None])[...,0]; return -.5*((r*r*w).sum(1)-(z*z).sum(1)+np.log(s2).sum(1))-np.log(np.diagonal(L,axis1=1,axis2=2)).sum(1)-np.log(S).sum()
    def resid(s,X):
        els=[s.el(X,k) for k in range(s.nc)]; rv=s.v[None]-sum([s.rv(q,s.t) for q in els]) if s.nc else np.repeat(s.v[None],len(X),0); ra=np.repeat(s.y[None],len(X),0)
        for q in els: x,y=s.sky(q,s.ta); ra=ra-(x*s.sp+y*s.cp)
        rh=None
        if s.hip:
            rh=np.repeat(s.yh[None],len(X),0)
            for k,q in enumerate(els):
                tt=s.th+365.25*np.linspace(-1.6,1.6,9); x,y=s.sky(q,tt); u=(tt-s.th)/365.25; rh=rh-np.c_[x.mean(1),y.mean(1),(x*u).sum(1)/(u*u).sum(),(y*u).sum(1)/(u*u).sum()]
        return rv,ra,rh
    def ll(s,X,part=False):
        rv,ra,rh=s.resid(X); jv=np.exp(X[:,7*s.nc+1:7*s.nc+1+s.nj])[:,s.iu]; lv=s.marg(rv,s.Bv,s.e[None]**2+jv**2,s.Sv) if 'norv' not in s.opt else np.zeros(len(X)); s2=s.ea[None]**2+np.exp(2*X[:,-1:]); A=s.A
        if s.hip: ra=np.c_[ra,rh]; A=np.r_[A,s.Ah]; s2=np.c_[s2,np.repeat(s.eh[None]**2,len(X),0)]
        la=s.marg(ra,A,s2,np.full(A.shape[1],100.)); return (lv,la) if part else lv+la
    def lp(s,X):
        ok=(X[:,7*s.nc]>.05)&(X[:,7*s.nc+1:-1]>np.log(.3)).all(1)&(X[:,7*s.nc+1:-1]<np.log(50)).all(1)&(X[:,-1]>np.log(.003))&(X[:,-1]<np.log(2))
        for k in range(s.nc): q=X[:,7*k:7*k+7]; ok&=(q[:,0]>s.lb[k])&(q[:,0]<s.ub[k])&(q[:,1]**2+q[:,2]**2<.9)&(q[:,4]>np.log(.01))&(q[:,4]<np.log(1000))&(abs(q[:,5])<1)
        if s.nc==2: a,b=s.el(X,0),s.el(X,1); ok&=(b[10]*(1-b[1])>a[10]*(1+a[1])*1.15) if 'inner' not in s.opt else (a[10]*(1-a[1])>b[10]*(1+b[1])*1.05)
        o=np.full(len(X),-np.inf)
        if ok.any(): Y=X[ok]; L=s.ll(Y)-.5*((Y[:,7*s.nc]-s.M1)/s.eM1)**2; o[ok]=np.where(np.isfinite(L),L,-np.inf)
        return o
    def wrap(s,X):
        X=X.copy()
        for k in range(s.nc): X[:,7*k+3]%=1; X[:,7*k+6]%=D
        return X
    def start(s,rng,n):
        o=[]
        for k in range(s.nc): e=rng.beta(1,3,n); w=rng.uniform(0,D,n); o+=[np.log(getattr(s,'Pin',911))+rng.normal(0,.03,n) if k==0 and s.P0!='wide' else rng.uniform(s.lb[k],s.ub[k],n),np.sqrt(e)*np.sin(w),np.sqrt(e)*np.cos(w),rng.random(n),np.log(rng.uniform(3,6,n)) if k==0 and s.P0!='wide' and not hasattr(s,'Pin') else rng.uniform(np.log(.5),np.log(60),n),rng.uniform(-1,-.8,n) if k==0 and s.P0!='wide' and not hasattr(s,'Pin') else rng.uniform(-1,1,n),rng.uniform(0,D,n)]
        return np.c_[np.array(o).T if o else np.zeros((n,0)),s.M1+rng.normal(0,s.eM1/2,n),rng.uniform(.3,2.2,(n,s.nj)),rng.uniform(-4.5,-2,n)]
def run(F,seed=0,nw=120,nopt=2500,nb=3000,ns=6000,X0=None):
    rng=np.random.default_rng(seed); Z=F.start(rng,nw*4) if X0 is None else X0; n=len(Z); l=F.lp(Z)
    for it in range(nopt):
        a,b=rng.integers(0,n,(2,n)); g=np.where(rng.random(n)<.1,1.,rng.uniform(.3,.9,n))[:,None]; best=Z[np.argsort(-l)[rng.integers(0,max(3,n//(8 if it<nopt/2 else 20)),n)]]; Y=F.wrap(Z+g*(Z[a]-Z[b])+((rng.random(n)<.3)[:,None]*.5*(best-Z) if it<nopt*.8 else 0)+rng.normal(0,1e-4,Z.shape)); cr=rng.random(Z.shape)<rng.choice([.3,.6,1.],n)[:,None]; Y=np.where(cr,Y,Z); y=F.lp(Y); u=np.log(rng.random(n))<y-l; Z[u],l[u]=Y[u],y[u]
    o=np.argsort(-l)[:nw]; Z,l=Z[o],l[o]; k=np.where(l>l[0]-25)[0]; Z=Z[rng.choice(k,nw)]+rng.normal(0,1e-4,(nw,F.nd)); Z=F.wrap(Z); l=F.lp(Z); bad=~np.isfinite(l); Z[bad]=Z[0] if np.isfinite(l[0]) else Z[np.argmax(l)]; l=F.lp(Z); H=[];HL=[];ac=[]; g0=2.38/np.sqrt(2*F.nd)
    for it in range(nb+ns):
        for h in(0,1):
            I=np.arange(h,nw,2); R=np.arange(1-h,nw,2); a=rng.choice(R,len(I)); b=rng.choice(R,len(I)); g=np.where(rng.random(len(I))<.1,1.,g0*rng.uniform(.2,1.2,len(I)))[:,None]; st=Z[a]-Z[b]; cr=rng.random(st.shape)<rng.choice([.3,.7,1.],len(I))[:,None]; Y=Z[I]+np.where(cr,g*st,0)+rng.normal(0,1e-5,st.shape); W=F.wrap(Y); y=F.lp(W); u=(a!=b)&(np.log(rng.random(len(I)))<y-l[I]); Z[I[u]]=Y[u]; l[I[u]]=y[u]; ac.append(u.mean())
        if it>=nb and it%15==0: H.append(Z.copy()); HL.append(l.copy())
    H=np.array(H); HL=np.array(HL); return F.wrap(H.reshape(-1,F.nd)),HL.ravel(),np.mean(ac)
q=lambda x:'%.4g +%.2g -%.2g'%(np.median(x),np.percentile(x,84.1)-np.median(x),np.median(x)-np.percentile(x,15.9))
def report(F,c,l,tag=''):
    b=c[[l.argmax()]]; pv=F.ll(b,True); print('%s best ln post %.2f (speeds %.1f, positions %.1f) parallax %.3f sets %s jitters %s sky %.3f'%(tag,l.max(),pv[0][0],pv[1][0],F.plx,F.U,np.exp(np.median(c[:,7*F.nc+1:-1],0)).round(1),np.exp(np.median(c[:,-1]))))
    for k in range(F.nc): E=F.el(c,k); B=F.el(b,k); print('  ','bc'[k],'P',q(E[0]),'e',q(E[1]),'K',q(E[8]),'m',q(E[4]/MJ),'i',q(np.degrees(np.arccos(E[6]))),'a',q(E[10]),'node',q(np.degrees(E[9])),'| 95%% P %.0f-%.0f m %.2f-%.2f e<%.2f | best P %.0f m %.2f e %.2f i %.0f'%(*np.percentile(E[0],[2.5,97.5]),*np.percentile(E[4]/MJ,[2.5,97.5]),np.percentile(E[1],95),B[0][0],B[4][0]/MJ,B[1][0],np.degrees(np.arccos(B[6][0]))))
    if F.nc==2: A,B=F.el(c,0),F.el(c,1); print('   mutual tilt',q(np.degrees(np.arccos(np.clip(A[6]*B[6]+A[7]*B[7]*np.cos(A[9]-B[9]),-1,1)))))
if __name__=='__main__':
    tag,nc,seed=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); op=sys.argv[4:]; t0=time.time(); F=F2(nc=nc,opt=op,**(dict(hip=(89.36997886,-37.84840526,-111.65,77.09,.75,.83,.88,1.01)) if 'hip1' in op else {})); kw={k:int(v) for k,v in(x.split('=') for x in op if '=' in x)}; c,l,a=run(F,seed,**kw); np.savez(f'rv/p2_{tag}_{seed}.npz',c=c,l=l); report(F,c,l,f'{tag} seed {seed} nights {len(F.t)}'); print('   sec %.0f accept %.2f'%(time.time()-t0,a),flush=True)
