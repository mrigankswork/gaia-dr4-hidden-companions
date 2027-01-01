import sys; from lib import *; import run as R, multiprocessing as mp, warnings; warnings.filterwarnings('ignore')
R.setup(); R.names=[]; T=pd.read_csv('tper.csv'); J=np.exp(np.linspace(np.log(.5),np.log(60),25)); NH=lambda f:not any(x in str(f) for x in('La Silla','Multiple','Paranal','ESO','European'))
def er(r,k,d): x=[abs(r.get(k+s,np.nan)) for s in('err1','err2')]; x=[y for y in x if np.isfinite(y)]; return np.mean(x) if x else d
def go(i):
    r=T.iloc[i]; D=R.prep(r.pl_name,'mlc','all' if NH(r.disc_facility) else False)
    if D is None or len(D['t'])<12: return None
    t,v,e=D['t'],D['v'],D['e']; B,k=base(t,D['oth'],np.ptp(t)); t,v,e,B=t[k],v[k],e[k],B[k]
    if len(t)<12 or len(t)<B.shape[1]+5: return None
    rng=np.random.default_rng(i); n=4000; P,eP=r.pl_orbper,er(r,'pl_orbper',0); ec=np.nan_to_num(r.pl_orbeccen); P=np.abs(rng.normal(P,eP,n)); Tp=rng.normal(r.pl_orbtper,er(r,'pl_orbtper',.05*r.pl_orbper),n); E=np.clip(np.abs(rng.normal(ec,er(r,'pl_orbeccen',0),n)),0,.95); om=np.radians(rng.normal(r.pl_orblper,er(r,'pl_orblper',0),n)) if np.isfinite(r.pl_orblper) else (rng.uniform(0,2*np.pi,n) if ec>.02 else np.zeros(n)); K=np.abs(rng.normal(r.pl_rvamp,er(r,'pl_rvamp',.1*r.pl_rvamp),n))
    if r.pl_orbtper<2.4e6: Tp+=2.4e6 if r.pl_orbtper>4e4 else 2.45e6
    C=np.array([a*kepler(t,p,q,o,tp) for a,p,q,o,tp in zip(K,P,E,om,Tp)]); sig=np.array([np.hypot(e,j) for j in J])
    QQ=[np.linalg.qr(B/s[:,None])[0] for s in sig]; cst=[-np.log(s).sum()-.5*np.linalg.slogdet((B/s[:,None]).T@(B/s[:,None]))[1] for s in sig]
    def ev(Y): o=[]; 
    def lk(Y):
        o=[]
        for s,Q,c in zip(sig,QQ,cst): W=Y/s; W=W-(W@Q)@Q.T; o.append(-.5*(W*W).sum(-1)+c)
        o=np.array(o); m=o.max(0); return m+np.log(np.exp(o-m).mean(0))
    def lnB(y,C): l=lk(y-C); m=l.max(); return lk(y[None])[0]-(m+np.log(np.exp(l-m).mean()))
    b=lnB(v,C); res=v-B@np.linalg.lstsq(B,v,rcond=None)[0]; sub=C[::8]; pw=[lnB(B@np.linalg.lstsq(B,v,rcond=None)[0]+rng.permutation(res)+C[j],sub) for j in rng.integers(n,size=60)]
    return dict(pl=r.pl_name,ref=re.sub('<[^>]*>','',str(r.pl_refname)).strip(),fac=str(r.disc_facility)[:20],pub=r.disc_pubdate,rpub=r.pl_pubdate,P=r.pl_orbper,K=r.pl_rvamp,n=len(t),phase_err=np.hypot(er(r,'pl_orbtper',.05*r.pl_orbper)/r.pl_orbper,er(r,'pl_orbper',0)/r.pl_orbper*abs(t.mean()-Tp.mean())/r.pl_orbper),lnNo=b,power=np.mean([-x for x in pw]>np.array(5)) if 0 else np.mean(np.array(pw)<-5),scatter=res.std())
import re
if __name__=='__main__':
    with mp.get_context('fork').Pool(5) as X: o=pd.DataFrame([r for r in X.imap_unordered(go,range(len(T)),chunksize=4) if r])
    o=o.sort_values('lnNo',ascending=False); o.to_csv('testC.csv',index=False); pd.set_option('display.width',230); print(len(o),'solutions',o.pl.nunique(),'planets; planet preferred (ln<-5):',o[o.lnNo<-5].pl.nunique(),'| no planet preferred (ln>5):',o[o.lnNo>5].pl.nunique()); print(o[o.lnNo>2].round(2).to_string(index=False))
