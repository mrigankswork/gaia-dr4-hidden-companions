"""GJ 784, CRIRES+ K2192 through the gas cell: velocities from the reduced archive spectra, own forward model.
spectrum(pixel) = continuum x blur[ star(shifted) x cell x air ], the star's pattern is solved for from all spectra together (with and without cell).
crv.py ORDER DETECTOR [key=value ...]   writes nirps/out/crv/<tag>_<order>_<det>.npz"""
import sys,os,glob,numpy as np,pandas as pd,warnings; import scipy.sparse as sp,scipy.linalg as sl; from astropy.io import fits; warnings.filterwarnings('ignore')
C=299792.458; RAW='nirps/raw/crp/'; LIB='nirps/raw/viperlib/'; OUT='nirps/out/crv/'
OPT=dict(tag='a',dv=.15,ds=.45,wdeg=2,ndeg=2,ip='g',reg=3.,passes=7,bg=0,tshift=1,floor=.004,edge=12,cellpow=0,deep=.12,inj=0.)
def lib(u0,u1,dv):
    """cell and air on a uniform ln(lambda) grid"""
    u=np.arange(u0,u1,dv/C); f=LIB+'cell_K.npy'
    if not os.path.exists(f):
        d=np.loadtxt(LIB+'CRp_SGC2_FTStmpl-HR0p007-WN3000-5000_Kband.dat'); w=1e8/d[::-1,0]; np.save(f,np.array([np.log(w),d[::-1,1]]))
    c=np.load(f); cell=np.interp(u,c[0],c[1]); a=fits.getdata(LIB+'stdAtmos_K.fits',1); la=np.log(18000.03+.01*np.arange(len(a))); A=[]
    for m in ('H2O','CH4','N2O','CO2','CO'):
        y=np.array(a[m],float); g=np.isfinite(y); y=np.clip(np.interp(u,la[g],y[g]),1e-6,None); A.append(np.log(y))
    return u,cell,np.array(A)
def bary(h):
    from astropy.time import Time; import astropy.units as U; from astropy.coordinates import SkyCoord,EarthLocation
    loc=EarthLocation.from_geodetic(-70.4045*U.deg,-24.6268*U.deg,2648*U.m); t=Time((h.mjd.values+h.end.values)/2,format='mjd',location=loc); dt=(t.jyear-2016.)
    c=SkyCoord((303.4773906+778.331e-3/3600*dt/np.cos(np.radians(45.16473)))*U.deg,(-45.1647305-159.939e-3/3600*dt)*U.deg); b=c.radial_velocity_correction(obstime=t).to(U.km/U.s).value
    return b,(t.tdb+t.light_travel_time(c)).jd
def load(od,de,o):
    h=pd.read_csv(RAW+'headers.csv'); h=h[(h.wl=='K2192')&(h.snr>40)].reset_index(drop=True); b,bjd=bary(h); D=[]
    if o['inj']: w=2*np.pi/6.65855*(bjd-2459500); b=b+o['inj']*1e-3*(-2.867*np.sin(w)+4.027*np.cos(w))   # fake planet, used only to test the code
    for i,r in h.iterrows():
        t=fits.getdata(RAW+r.f,1); m=(t['ORDER'][0]==od)&(t['DETEC'][0]==de); w=np.array(t['WAVE'][0][m],float)*10; f=np.array(t['FLUX'][0][m],float); e=np.array(t['ERR'][0][m],float); q=np.array(t['QUAL'][0][m]); x=np.array(t['XPOS'][0][m],float); s=np.nanmedian(f); ok=np.isfinite(f)&np.isfinite(e)&(q==0)&(x>o['edge'])&(x<2049-o['edge'])&(f>.02*s); f=f/s; e=np.hypot(e/s,o['floor'])
        D.append(dict(x=(x-1024.5)/1024,lw=np.log(w),f=np.where(ok,f,1),e=np.where(ok,e,1e6),ok=ok,cell=r['INS1 OPTI1 NAME']=='GAS_SGC',berv=b[i],bjd=bjd[i],snr=r.snr,name=r.f))
    return D
class Chunk:
    def __init__(s,od,de,o):
        s.o=o; s.D=load(od,de,o); lo=min(d['lw'].min() for d in s.D); hi=max(d['lw'].max() for d in s.D); p=14/C; s.u,s.cell,s.A=lib(lo-p,hi+p,o['dv']); s.cell=s.cell/np.percentile(s.cell,98); s.hk=int(round(9./o['dv'])); s.vk=np.arange(-s.hk,s.hk+1)*o['dv']; bm=max(abs(d['berv']) for d in s.D)+16
        s.g=np.arange(s.u[0]-bm/C,s.u[-1]+bm/C,o['ds']/C); s.S=np.ones(len(s.g)); s.use=[j for j in range(5) if s.A[j].min()<-.01]; s.nA=len(s.use)
        s.names=['rv','sig']+(['asy','kur'] if o['ip']=='h' else [])+['ts']*bool(o['tshift'])+['a%d'%j for j in s.use]+['w%d'%k for k in range(o['wdeg']+1)]+['n%d'%k for k in range(o['ndeg']+1)]+(['bg'] if o['bg'] else []); s.ix={n:i for i,n in enumerate(s.names)}
        s.sd=np.array([3. if n=='rv' else .25 if n=='sig' else .08 if n in('asy','kur') else .3 if n=='ts' else (1. if n=='a0' else .35) if n[0]=='a' else (3.,1.,.6,.3,.3)[int(n[1])] if n[0]=='w' else 1. if n[0]=='n' else .03 for n in s.names]); s.p0=np.array([0. if n in('rv','asy','kur') else 1.3 if n=='sig' else .0 if n=='ts' else 1.2 if n[0]=='a' else 1. if n=='n0' else 0. for n in s.names]); s.p=np.array([s.p0.copy() for _ in s.D]); s.chi=np.zeros(len(s.D))
    def kern(s,p):
        z=s.vk/p[s.ix['sig']]; k=np.exp(-z*z/2)
        if s.o['ip']=='h': k=k*(1+p[s.ix['asy']]*(z**3-3*z)+p[s.ix['kur']]*(z**4-6*z*z+3))
        return k/k.sum()
    def air(s,p):
        L=sum(p[s.ix['a%d'%j]]*s.A[j] for j in s.use)
        if s.o['tshift']: L=np.interp(s.u,s.u+p[s.ix['ts']]/C,L)
        return np.exp(L)
    def hires(s,d,p,S=None):
        t=s.air(p)*(s.cell if d['cell'] else 1.); z=np.log(1+(p[0]-d['berv'])/C); return (np.interp(s.u-z,s.g,s.S) if S is None else S)*t
    def lam(s,d,p): return d['lw']+np.polynomial.polynomial.polyval(d['x'],p[[s.ix['w%d'%k] for k in range(s.o['wdeg']+1)]])/C
    def model(s,d,p,full=False):
        y=np.convolve(s.hires(d,p),s.kern(p),'same'); l=s.lam(d,p); m=np.interp(l,s.u,y); n=np.polynomial.polynomial.polyval(d['x'],p[[s.ix['n%d'%k] for k in range(s.o['ndeg']+1)]]); b=p[s.ix['bg']] if s.o['bg'] else 0.
        if not full: return n*(m+b)
        return n*(m+b),n,m+b,(np.interp(l+.05/C,s.u,y)-np.interp(l-.05/C,s.u,y))/.1
    def fit(s,i,free,it=8):
        d=s.D[i]; p=s.p[i].copy(); free=[s.ix[n] for n in s.names if n in free or (n[0] in free and n not in('asy',))]; w0=1/d['e']**2; last=None
        for k in range(it):
            f,n,m,dl=s.model(d,p,True); J=np.zeros((len(f),len(free)))
            for a,j in enumerate(free):
                q=s.names[j]
                if q[0]=='w': J[:,a]=n*dl*d['x']**int(q[1])
                elif q[0]=='n': J[:,a]=m*d['x']**int(q[1])
                elif q=='bg': J[:,a]=n
                else: h={'rv':.03,'sig':.02,'ts':.03,'asy':.01,'kur':.01}.get(q,.02); pp=p.copy(); pp[j]+=h; J[:,a]=(s.model(d,pp)-f)/h
            r=d['f']-f; z=r/d['e']; c=max(1.,1.48*np.median(abs(z[d['ok']]))); w=w0/c**2*np.where(abs(z)>4*c,(4*c/np.maximum(abs(z),1e-9))**2,1); H=(J*w[:,None]).T@J+np.diag(1/s.sd[free]**2); g=J.T@(w*r)-(p[free]-s.p0[free])/s.sd[free]**2; st=np.linalg.solve(H,g); st=np.clip(st,-2*s.sd[free],2*s.sd[free]); p[free]+=st; p[s.ix['sig']]=np.clip(p[s.ix['sig']],.6,3.5)
            if abs(st/np.sqrt(np.diag(np.linalg.inv(H)))).max()<.02: break
        s.p[i]=p; f=s.model(d,p); z=(d['f']-f)[d['ok']]; s.chi[i]=1.48*np.median(abs(z)); return np.sqrt(np.diag(np.linalg.inv(H)))[free.index(0)] if 0 in free else np.nan
    def star(s,only=None):
        """linear solve for the star's own pattern, all spectra together"""
        K=len(s.g); N=sp.csr_matrix((K,K)); B=np.zeros(K); U=len(s.u)
        for i,d in enumerate(s.D):
            if only is not None and not only[i]: continue
            p=s.p[i]; l=s.lam(d,p); ok=np.where(d['ok'])[0]; f,n,m,_=s.model(d,p,True); r=(d['f']-f)/d['e']; c=max(1.,1.48*np.median(abs(r[ok]))); ok=ok[abs(r[ok])<5*c]; pos=(l[ok]-s.u[0])/(s.u[1]-s.u[0]); j=pos.astype(int); a=pos-j; k=s.kern(p); R=np.arange(len(ok)); off=np.arange(-s.hk,s.hk+1)
            cols=(j[:,None]+off[None]); val=np.zeros((len(ok),len(off)+1)); val[:,:-1]+=(1-a)[:,None]*k[None,::-1]; val[:,1:]+=a[:,None]*k[None,::-1]; cols=np.c_[cols,cols[:,-1]+1]; good=(cols>=0)&(cols<U); P=sp.csr_matrix((val[good],(np.repeat(R,val.shape[1]).reshape(val.shape)[good],cols[good])),shape=(len(ok),U))
            t=s.air(p)*(s.cell if d['cell'] else 1.); z=np.log(1+(p[0]-d['berv'])/C); q=(s.u-z-s.g[0])/(s.g[1]-s.g[0]); qj=np.clip(q.astype(int),0,K-2); qa=q-qj; Hm=sp.csr_matrix((np.r_[(1-qa)*t,qa*t],(np.r_[np.arange(U),np.arange(U)],np.r_[qj,qj+1])),shape=(U,K)); M=sp.diags(n[ok])@(P@Hm); w=1/(d['e'][ok]*c)**2; N=N+(M.T@sp.diags(w)@M); b=p[s.ix['bg']]*n[ok] if s.o['bg'] else 0.; B+=M.T@(w*(d['f'][ok]-b))
        D2=sp.diags([1,-2,1],[0,1,2],shape=(K-2,K)); lam=s.o['reg']*1e3; N=N+lam*(D2.T@D2)+10*sp.eye(K); B=B+10.; bw=int(max(abs(N.tocoo().row-N.tocoo().col))); ab=np.zeros((bw+1,K)); N=N.todia()
        for off,row in zip(N.offsets,N.data):
            if off>=0 and off<=bw: ab[bw-off,off:]=row[off:]
        s.S=np.clip(sl.solveh_banded(ab,B),.0,1.6)
def run(od,de,o,verbose=True):
    c=Chunk(od,de,o); n=len(c.D); e=np.zeros(n)
    for i in range(n): c.fit(i,('w','n','ts','a0','sig','a1','a2','a3','a4') if False else ('w','n'),12)
    for ps in range(o['passes']):
        fr=['w','n','sig','ts','bg']+['a%d'%j for j in c.use]
        if ps>=1: fr+=['rv']
        if ps>=2: fr+=['asy','kur']
        cl=np.array([d['cell'] for d in c.D]); F=lambda i:fr if cl[i] else [q for q in fr if q!='ts']
        if 'ts' in c.ix and ps>0: c.p[~cl,c.ix['ts']]=np.median(c.p[cl,c.ix['ts']])
        if ps==0:
            for i in range(n): c.fit(i,F(i),8)
        else:
            for i in range(n): e[i]=c.fit(i,F(i),6)
        c.star()
        if verbose: print(od,de,'pass',ps,'residual %.4f'%np.median(c.chi),'rv scatter cell %.1f free %.1f m/s'%tuple(1e3*1.48*np.median(abs(c.p[k,0]-np.median(c.p[k,0]))) for k in (np.array([d['cell'] for d in c.D]),np.array([not d['cell'] for d in c.D]))),'sig %.2f ts %.3f'%(np.median(c.p[:,1]),np.median(c.p[:,c.ix['ts']]) if 'ts' in c.ix else 0),'air',c.use,flush=True)
    for i in range(n): e[i]=c.fit(i,F(i),8)
    np.savez(OUT+'%s_%d_%d.npz'%(o['tag'],od,de),p=c.p,names=c.names,e=e,chi=c.chi,S=c.S,g=c.g,bjd=[d['bjd'] for d in c.D],cell=[d['cell'] for d in c.D],snr=[d['snr'] for d in c.D],berv=[d['berv'] for d in c.D],fname=[d['name'] for d in c.D]); return c
if __name__=='__main__':
    o=dict(OPT); 
    for a in sys.argv[3:]: k,v=a.split('='); o[k]=type(OPT[k])(v)
    run(int(sys.argv[1]),int(sys.argv[2]),o)
