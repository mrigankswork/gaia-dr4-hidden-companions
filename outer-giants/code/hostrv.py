"""known planet(s) + optional outer orbit, CORALIE (hosts_rv.csv) + HARPS RVBank; rule of HOSTS-PLAN.md part A. usage: hostrv.py star P1[,P2..] [nshuf]"""
import sys,os,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); from scipy.optimize import least_squares,minimize
star=sys.argv[1]; BANK=os.environ.get('BANK',star); PK=[float(x) for x in sys.argv[2].split(',')]; WD=[float(x) for x in os.environ.get('WD',','.join(['.03']*len(PK))).split(',')]; NS=int(sys.argv[3]) if len(sys.argv)>3 else 0; D=2*np.pi; SH={'C98':-51.,'C07':0.,'C14':2.5,'C24':8.}
HSD=float(os.environ.get('HSD','30')) # freedom of the HARPS zero points before/after June 2015 (m/s)
def load():
    L=[]
    if os.path.exists('exo/hosts_rv.csv'):
        d=pd.read_csv('exo/hosts_rv.csv'); d=d[d.nm==star].dropna(subset=['rv','e']); d=d[~d.mjd.between(60490.4,60492.9)&~d.mjd.between(60605,60605.9)&(d.e<.02)]
        if len(d): d['g']=np.select([d.mjd<54252,d.mjd<56972,d.mjd<60380],['C98','C07','C14'],'C24'); L.append(pd.DataFrame(dict(g=d.g,t=d.bjd-2400000,v=d.rv*1e3-d.g.map(SH),e=d.e*1e3,fw=d.fwhm*1e3,bi=d.bis*1e3,co=d.con)))
    h=pd.read_csv('../rvbank/HARPS_RVBank_ver02.csv',low_memory=False); h=h[h.target.astype(str).str.replace('[ _-]','',regex=True).str.upper()==BANK]
    if len(h): t=h.BJD-2400000; c=[x for x in h.columns if 'FWHM' in x.upper()]; b=[x for x in h.columns if 'BIS' in x.upper()]; k=[x for x in h.columns if 'CONTRAST' in x.upper()]; L.append(pd.DataFrame(dict(g=np.where(t<57163,'H03','H15'),t=t,v=h.RV_mlc_nzp,e=h.e_RV_mlc_nzp,fw=pd.to_numeric(h[c[0]],errors='coerce')*1e3 if c else np.nan,bi=pd.to_numeric(h[b[0]],errors='coerce')*1e3 if b else np.nan,co=pd.to_numeric(h[k[0]],errors='coerce') if k else np.nan)))
    d=pd.concat(L); d=d[np.isfinite(d.v)&(d.e>0)]; d.loc[d.g=='H15','v']-=float(os.environ.get('STEP','0')); d['n']=np.floor(d.t-.2); d['w']=1/d.e**2; o=d.groupby(['g','n']).apply(lambda q:pd.Series({**{k:np.average(q[k],weights=q.w) for k in('t','v','fw','bi','co')},'e':q.w.sum()**-.5}),include_groups=False).reset_index(); m=o.groupby('g').v.transform('median'); o=o[(o.v-m).abs()<400]; c='exo/out/clip_%s.txt'%star; o=o[~o.n.isin(np.loadtxt(c,ndmin=1))] if os.path.exists(c) and 'NOCLIP' not in os.environ else o; o=o[o.groupby('g').v.transform('size')>=3]; C=o.g.str[0]=='C'; 
    for k in(C,~C): o.loc[k,'v']-=o[k].v.median()
    return o.sort_values('t').reset_index(drop=True)
def kep(t,P,e,w,ph):
    M=D*(((t-55000)/P-ph)%1); E=M+e*np.sin(M)
    for _ in range(40): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.c_[np.cos(f)+e,-np.sin(f)]
class Fit:
    def __init__(s,o,sg): s.o,s.sg=o,sg; G=sorted(o.g.unique()); C=[g for g in G if g[0]=='C']; cols=[(o.g.str[0]=='C')*1.,(o.g.str[0]=='H')*1.]; s.B=np.array([c for c in cols if c.any()]+[(o.g==g)*1. for g in G]).T; s.pr=np.r_[np.zeros(sum(c.any() for c in cols)),[1/20. if g[0]=='C' else 1/HSD for g in G]] # HARPS before/after the June 2015 fibre change: free offset +-30 m/s
    def res(s,p,np_,ext):
        t=s.o.t.values; X=[kep(t,np.exp(p[4*k]),min(np.hypot(p[4*k+1],p[4*k+2])**2,.93),0,p[4*k+3]) for k in range(np_)]; 
        if ext: x=(t-55000)/3000; X.append(np.array([x**(j+1) for j in range(ext)]).T)
        A=np.hstack(X+[s.B]); pr=np.r_[np.zeros(A.shape[1]-len(s.pr)),s.pr]; Q=np.vstack([A/s.sg[:,None],np.diag(pr)]); y=np.r_[s.o.v.values/s.sg,np.zeros(len(pr))]; b=np.linalg.lstsq(Q,y,rcond=None)[0]; s.b,s.A=b,A; return y-Q@b
    def best(s,starts,ext=0,n=12,w=None,seed=1):
        r=np.random.default_rng(seed); B=None; np_=len(starts)
        for i in range(n):
            p0=[];lo=[];hi=[]
            for (P,wd) in starts: p0+=[np.log(P)+r.uniform(-wd,wd)*.8,*r.normal(0,.35,2),r.uniform()]; lo+=[np.log(P)-wd,-.96,-.96,-1.5]; hi+=[np.log(P)+wd,.96,.96,2.5]
            q=least_squares(s.res,np.clip(p0,np.array(lo)+1e-4,np.array(hi)-1e-4),bounds=(lo,hi),args=(np_,ext),max_nfev=80)
            if B is None or q.cost<B.cost: B=q
        s.res(B.x,np_,ext); return B
def lnl(o,F,B,np_,ext):
    r=o.v.values-F.A@F.b; L=0; J={}
    for g in sorted(o.g.unique()):
        m=(o.g==g).values; f=lambda j:.5*(r[m]**2/(o.e.values[m]**2+j*j)+np.log(o.e.values[m]**2+j*j)).sum(); js=np.geomspace(.3,40,120); v=[f(j) for j in js]; k=int(np.argmin(v)); L-=v[k]; J[g]=js[k]
    return L,J,r
def run(o,starts,ext,n=12):
    sg=np.hypot(o.e.values,4.)
    for _ in range(3): F=Fit(o,sg); B=F.best(starts,ext,n); L,J,r=lnl(o,F,B,len(starts),ext); sg=np.hypot(o.e.values,o.g.map(J).values)
    return L,J,r,B,F
def show(B,F,np_):
    for k in range(np_): p=B.x[4*k:4*k+4]; b=F.b[2*k:2*k+2]; print('     P %.1f e %.2f K %.1f'%(np.exp(p[0]),min(np.hypot(p[1],p[2])**2,.93),np.hypot(*b)))
if __name__=='__main__':
    o=load(); print(star,'nights',o.g.value_counts().to_dict(),'span %.0f-%.0f'%(o.t.min(),o.t.max())); known=[(P,w) for P,w in zip(PK,WD)]
    R={}
    for nm,st,ext in(('known only',known,0),('+ line',known,1),('+ parabola',known,2),('+ outer 1000-4000',known+[(2000,.69)],0),('+ outer 4000-60000',known+[(15500,1.35)],0)): L,J,r,B,F=run(o,st,ext); R[nm]=(L,J,r,B,F); print('%-20s ln L %.1f gain %.1f jitter %s'%(nm,L,L-R['known only'][0],{k:round(v,1) for k,v in J.items()})); show(B,F,len(st)); 
    F=R['+ parabola'][4]; print('line m/s/yr %.2f'%(R['+ line'][4].b[2*len(known)]/3000*365.25))
    if NS:
        L0,J,r,B,F=R['known only']; m0=F.A@F.b; rng=np.random.default_rng(int(sys.argv[4]) if len(sys.argv)>4 else 5); G=[]
        for k in range(NS):
            q=o.copy(); z=r/np.hypot(o.e,o.g.map(J)).values
            for g in o.g.unique(): i=np.where(o.g==g)[0]; z[i]=z[rng.permutation(i)]
            q['v']=m0+z*np.hypot(o.e,o.g.map(J)).values; a=run(q,known,0,4)[0]; G.append(max(run(q,known+[(2000,.69)],0,4)[0],run(q,known+[(15500,1.35)],0,4)[0])-a)
        print('shuffles: largest gain %.1f, median %.1f'%(max(G),np.median(G)))
