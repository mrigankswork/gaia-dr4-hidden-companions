import sys; from lib import *; import multiprocessing as mp, warnings; warnings.filterwarnings('ignore')
FORCE={'HD 133131 A':'HD133131A','HD 133131 B':'HD133131B','HD 196067':'HD196067','HD 99492':'HD99492'}
def setup():
    global p,b,S,T,names; p,b=load(); S=b.groupby('target').agg(ra=('ra','median'),dec=('dec','median'),n=('BJD','size')).reset_index(); T=cKDTree(XY(S.ra,S.dec))
def star(host,ra,dec):
    if host in FORCE: return FORCE[host]
    i=T.query_ball_point(XY(ra,dec)[0],np.radians(60/3600)); return None if not len(i) else S.iloc[i].sort_values('n').iloc[-1].target
def err(r,a,default):
    x=np.nanmean([abs(r[a+'err1']),abs(r[a+'err2'])]) if pd.notna(r[a+'err1']) or pd.notna(r[a+'err2']) else np.nan; return x if np.isfinite(x) else default
def prep(pl,col='mlc',old=False):
    r=p[p.pl_name==pl]; host=r.hostname.iloc[0]; d=r[r.disc_pubdate.notna()]; 
    if not len(d): return None
    d=d.sort_values('default_flag').iloc[-1]; tg=star(host,d.ra,d.dec)
    if tg is None: return None
    s=sols(p,pl); t,v,e=nightly(b[b.target==tg],col); cut=jd(d.disc_pubdate); k=np.ones(len(t),bool) if old=='all' else (t<cut) if old else (t>=cut); oth=[]
    for o in p[(p.hostname==host)&(p.pl_name!=pl)].pl_name.unique():
        c=current(p,o)
        if c is not None: oth.append((c.pl_orbper,np.nan_to_num(c.pl_orbeccen)))
    return dict(pl=pl,host=host,target=tg,pub=d.disc_pubdate,t=t[k],v=v[k],e=e[k],sols=s,oth=oth,contro=int(p[p.pl_name==pl].pl_controv_flag.max()),nall=len(t))
def one(D,s,nt=2000,rng=None,P=None,add=None):
    P0=s.pl_orbper; P=P or P0; K=abs(s.pl_rvamp); ecc=min(.95,np.nan_to_num(s.pl_orbeccen)); om=np.radians(np.nan_to_num(s.pl_orblper)); t,v,e=D['t'],D['v'],D['e']; n=dict(why='')
    if len(t)<12: return dict(v='-',why='%d new nights'%len(t))
    if np.ptp(t)<P: return dict(v='-',why='new data shorter than the period')
    if add is not None: v=v+K*kepler(t,P,ecc,om,add*P)
    f=Fit(t,v,e,D['oth'],1/P,err(s,'pl_orbper',0)/P0**2*(P0/P)**2*0+err(s,'pl_orbper',0)/P0**2,ecc>.2)
    if not f.ok: return dict(v='-',why=f.why)
    q=f.test(K,err(s,'pl_rvamp',.1*K),ecc,om,D['oth'],nt,rng)
    if q is None: return dict(v='-',why=f.why)
    return dict(v=q,why='',n=f.n,span=f.span,P=P,Pfit=f.P,K=K,eK=err(s,'pl_rvamp',.1*K),e=ecc,A=f.A,S=f.S,jit=f.j,p0=f.p0,p1=f.p1,samp=f.samp,h1=f.h1,h0=f.h0,cut=f.cut,gain=f.gain)
def real(a):
    pl,col,old=a; D=prep(pl,col,old)
    if D is None or D['sols'] is None: return None
    R=[one(D,s) for s in D['sols']]; V=[r['v'] for r in R]
    v='-' if all(x=='-' for x in V) else 'PERSISTS' if 'PERSISTS' in V else 'FADED' if all(x=='FADED' for x in V) else 'CHANGED' if all(x in('CHANGED','FADED') for x in V) else 'UNDECIDED'
    o=dict(pl=pl,host=D['host'],target=D['target'],pub=D['pub'],contro=D['contro'],verdict=v,nnew=len(D['t']),why=R[0]['why'])
    for i,r in enumerate(R): o.update({k+str(i+1):x for k,x in r.items() if k!='why'})
    return o
def fake(a):
    seed,mode=a; rng=np.random.default_rng(seed)
    for _ in range(200):
        D=prep(names[rng.integers(len(names))])
        if D is None or D['sols'] is None or len(D['t'])<12: continue
        s=D['sols'][1]; D['oth']=D['oth']+[(s.pl_orbper,np.nan_to_num(s.pl_orbeccen))]; span=np.ptp(D['t']); P=np.exp(rng.uniform(np.log(2),np.log(min(1000,span))))
        if any(abs(1/P-1/q[0])<2/span for q in D['oth']): continue
        r=one(D,s,2000,rng,P,rng.random() if mode=='inject' else None)
        if r['v'] in('-',): continue
        return dict(pl=D['pl'],P=P,**{k:x for k,x in r.items() if k not in('P',)})
if __name__=='__main__':
    setup(); names=sorted(p[p.discoverymethod=='Radial Velocity'].pl_name.unique()); mode=sys.argv[1]; col=sys.argv[2] if len(sys.argv)>2 else 'mlc'
    fac=p[p.disc_facility.notna()].drop_duplicates('pl_name').set_index('pl_name').disc_facility; NB={n for n in names if not any(x in str(fac.get(n,'')) for x in('La Silla','Multiple','Paranal','ESO','European'))}
    with mp.get_context('fork').Pool(5) as X:
        if mode in('null','inject'):
            R=[r for r in X.imap_unordered(fake,[(i+(11000 if mode=='null' else 15000),mode) for i in range(200)]) if r]; o=pd.DataFrame(R); o.to_csv('control_%s.csv'%mode,index=False); print(mode,len(o),o.v.value_counts().to_dict())
        else:
            R=[r for r in X.imap_unordered(real,[(n,col,'all' if mode=='B' else mode=='old') for n in names if mode!='B' or n in NB],chunksize=4) if r]; o=pd.DataFrame(R).sort_values('pl'); o.to_csv('verdicts_%s_%s.csv'%(mode,col),index=False); print(mode,col,'rows',len(o),'tested',(o.verdict!='-').sum())
