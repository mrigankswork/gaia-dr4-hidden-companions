"""blind search of CENSUS-PLAN.md on the stars read so far. usage: census.search.py [nshuf]"""
import sys,glob,re,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); rng=np.random.default_rng(3)
NS=int(sys.argv[1]) if len(sys.argv)>1 else 200; S=pd.read_csv('exo/census_stars.csv',dtype={'gaia_dr4_id':str}).set_index('nm'); R=pd.concat([pd.read_csv(f) for f in glob.glob('exo/census_rv_*.csv')]).drop_duplicates('dp').dropna(subset=['rv','e']); SH={'C98':-51.,'C07':0.,'C14':2.5,'C24':8.}
fr=np.unique(np.r_[np.arange(1/8000,1/20,2.2e-5),1/np.geomspace(300,8000,400)]); Pd=1/fr
def prep(d):
    d=d[~d.mjd.between(60490.4,60492.9)&~d.mjd.between(60605,60605.9)&(d.e<.02)].copy(); d['ins']=np.select([d.mjd<54252,d.mjd<56972,d.mjd<60380],['C98','C07','C14'],'C24'); d['v']=d.rv*1e3-d.ins.map(SH); d['s']=d.e*1e3; d['t']=d.bjd-2400000; d=d[(d.v-d.v.median()).abs()<3000]; d['night']=np.floor(d.t-.2); d['w']=1/d.s**2; d['fw'],d['bi'],d['co']=d.fwhm*1e3,d.bis*1e3,d.con
    a=d.groupby(['ins','night']); o=pd.DataFrame({k:a.apply(lambda g,k=k:np.average(g[k],weights=g.w),include_groups=False) for k in('t','v','fw','bi','co')}); o['s']=a.w.sum()**-.5; o=o.reset_index(); return o[o.groupby('ins').v.transform('size')>=3].sort_values('t').reset_index(drop=True)
def design(o,par,zs=20.): I=sorted(o.ins.unique()); Z=np.array([(o.ins==i)*1. for i in I]).T; x=(o.t.values-57000)/3000; B=[np.ones(len(o))[:,None],x[:,None]]+([x[:,None]**2] if par else []); return np.hstack([Z]+B),np.r_[np.full(len(I),zs),np.full(len(B)+0,1e4)],I
def power(Y,o,sg,B,S0): # gain at every frequency for columns of Y; prior on zero points through pseudo-data
    W=1/sg; A=np.vstack([B*W[:,None],np.diag(1/S0)]); Q,_=np.linalg.qr(A); t=o.t.values-57000; C=np.cos(2*np.pi*np.outer(t,fr))*W[:,None]; Sn=np.sin(2*np.pi*np.outer(t,fr))*W[:,None]; q=Q[:len(t)]; C2=C-q@(q.T@C); S2=Sn-q@(q.T@Sn); Yw=Y*W[:,None]; Yr=Yw-q@(q.T@Yw)
    # pseudo-data part of projections: C has zeros there, its projected tail = -Qtail (q.T C)
    qt=Q[len(t):]; Ct=-qt@(q.T@C); St=-qt@(q.T@Sn); Yt=-qt@(q.T@Yw); cc=(C2**2).sum(0)+(Ct**2).sum(0); ss=(S2**2).sum(0)+(St**2).sum(0); cs=(C2*S2).sum(0)+(Ct*St).sum(0); yc=C2.T@Yr+Ct.T@Yt; ys=S2.T@Yr+St.T@Yt; D=cc*ss-cs**2+1e-12; return .5*((yc**2)*ss[:,None]-2*yc*ys*cs[:,None]+(ys**2)*cc[:,None])/D[:,None]
def fitres(y,o,sg,B,S0,f=None):
    t=o.t.values-57000; X=B if f is None else np.c_[B,np.cos(2*np.pi*t*f),np.sin(2*np.pi*t*f)]; s0=S0 if f is None else np.r_[S0,1e4,1e4]; w=1/sg**2; x=np.linalg.solve(X.T@(X*w[:,None])+np.diag(1/s0**2),X.T@(y*w)); return X@x,x
def jit(o,r):
    j=np.zeros(len(o))
    for i in o.ins.unique(): m=(o.ins==i).values; u=r[m]; s=o.s.values[m]; j[m]=np.sqrt(max((1.4826*np.median(abs(u-np.median(u))))**2-np.median(s)**2,2.25))
    return np.hypot(o.s.values,j)
def search(o,par,extra=None):
    B,S0,I=design(o,par); B0=B
    if extra is not None: t=o.t.values-57000; B=np.c_[B,np.cos(2*np.pi*t*extra),np.sin(2*np.pi*t*extra),np.cos(4*np.pi*t*extra),np.sin(4*np.pi*t*extra)]; S0=np.r_[S0,1e4,1e4,1e4,1e4]
    y=o.v.values; sg=np.hypot(o.s.values,8.); 
    for _ in range(3): p=power(y[:,None],o,sg,B,S0)[:,0]; f=fr[p.argmax()]; m,x=fitres(y,o,sg,B,S0,f); sg=jit(o,y-m)
    p=power(y[:,None],o,sg,B,S0)[:,0]; f=fr[p.argmax()]; m,x=fitres(y,o,sg,B,S0,f); m0,_=fitres(y,o,sg,B,S0); z=(y-m0)/sg; Y=np.empty((len(y),NS))
    for k in range(NS):
        q=np.arange(len(y))
        for i in I: u=np.where(o.ins==i)[0]; q[u]=rng.permutation(u)
        Y[:,k]=m0+z[q]*sg
    G=power(Y,o,sg,B,S0).max(0); act={}
    for c in('fw','bi','co'):
        a=o[c].values.astype(float); a=np.where(np.isfinite(a),a,np.nanmedian(a)); b0,s00,_=design(o,False,1e4); aa=a-pd.Series(a).groupby(o.ins).transform('median').values; sa=np.full(len(a),1.4826*np.median(abs(aa))+1e-9); pa=power(a[:,None],o,sa,b0,s00)[:,0]; act[c]=pa[abs(np.log(fr/f))<.05].max()
    dm=lambda c:(o[c]-o.groupby('ins')[c].transform('median')).values; r=[np.corrcoef(y-m0,dm(c))[0,1] for c in('fw','bi')]; return dict(P=1/f,gain=p.max(),shuf=G.max(),p99=np.quantile(G,.99),K=np.hypot(*x[-2:]),rms=np.std(y-m),act=max(act.values()),rf=r[0],rb=r[1],f=f,G=G)
if __name__=='__main__':
    L=[];allG=[]
    cnt=R.groupby('nm').size(); 
    for nm in [n for n in S.index if n in cnt.index and cnt[n]>=.97*S.spec[n]]:
        o=prep(R[R.nm==nm]); 
        if len(o)<20: continue
        a=search(o,False); b=search(o,True) if a['gain']>=15 else None; allG+=list(a['G'][:50]); P=a['P']; bad=min(abs(np.log(P/x)) for x in(365.25,182.6,29.53))<.05
        sec=search(o,False,a['f']) if a['gain']>=15 else None
        lead=lambda q:q is not None and q['gain']>=20 and q['gain']>q['shuf'] and q['act']<10 and max(abs(q['rf']),abs(q['rb']))<.5 and min(abs(np.log(q['P']/x)) for x in(365.25,182.6,29.53))>=.05
        L.append(dict(nm=nm,kind=S.kind[nm],known=S.known[nm] if isinstance(S.known[nm],str) else '',n=len(o),P=P,gain=a['gain'],shuf=a['shuf'],K=a['K'],rms=a['rms'],act=a['act'],rf=a['rf'],rb=a['rb'],LEAD=lead(a) and lead(b) and abs(np.log(b['P']/P))<.1,Pp=b['P'] if b else np.nan,gp=b['gain'] if b else np.nan,P2=sec['P'] if sec else np.nan,g2=sec['gain'] if sec else np.nan,s2=sec['shuf'] if sec else np.nan,K2=sec['K'] if sec else np.nan,act2=sec['act'] if sec else np.nan,LEAD2=lead(sec),gaiap=S.top_p_exist[nm],gaiam=S.top_mass_mjup_50[nm],gaiaa=S.top_sep_au_50[nm]))
    L=pd.DataFrame(L); L.to_csv('exo/census_out.csv',index=False); pd.set_option('display.width',260,'display.max_rows',300,'display.max_columns',40); print('stars',len(L),'shuffled copies with gain >= 20: %d of %d, 99.9%% level %.1f'%((np.array(allG)>=20).sum(),len(allG),np.quantile(allG,.999))); print(L[(L.gain>=20)|(L.kind=='control')|L.LEAD|L.LEAD2].round(2).to_string(index=False))
