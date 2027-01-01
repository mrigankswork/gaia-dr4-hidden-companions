"""Our own size check: joint fit of all TESS dips.   python3 get.py <TIC>...  then  python3 fit.py 1036|2357|3185 [free] [QLP] [T200]
k (size ratio), b (impact), rho (star density, prior unless 'free'), q1 q2 (limb darkening, loose priors), P, T0. Own transit model, built from rings of the star."""
import sys,glob,numpy as np; from astropy.io import fits; from scipy.optimize import least_squares
C={'1036':('146172354',3.779521254959,2459292.60677-0,1.06,.05,1.176,.059,3.39,.36,.22),'2357':('124206468',7.0924883,2459329.732281,1.29,.08,1.54,.06,3.3,.28,.24),'3185':('363661031',3.5601365,2459355.303805,1.50,.10,2.20,.07,2.9,.26,.25)}
tic,P0,T00,MS,eM,RS,eR,dur,u10,u20=C[sys.argv[1]]; free='free' in sys.argv; only=[a for a in sys.argv[2:] if a in('QLP','SPOC')]
rho0=MS/RS**3; erho=rho0*np.hypot(eM/MS,3*eR/RS)
def overlap(z,k):      # fraction geometry: blocked share of a uniform disc of radius 1 by disc k
    o=np.zeros_like(z); i=z<=1-k; o[i]=k*k; m=(z>1-k)&(z<1+k); zz=z[m]
    a=np.arccos(np.clip((zz*zz+k*k-1)/(2*zz*k),-1,1)); b=np.arccos(np.clip((zz*zz+1-k*k)/(2*zz),-1,1)); o[m]=(k*k*a+b-.5*np.sqrt(np.maximum((-zz+k+1)*(zz+k-1)*(zz-k+1)*(zz+k+1),0)))/np.pi; return o
R=np.sqrt(1-((np.arange(60)+.5)/60)**2)[::-1]  # ring edges, denser at the limb
def flux(z,k,u1,u2):   # quadratic limb darkening as a sum of uniform discs of radius r: I(mu) built from steps
    e=np.r_[R,1.]; mu=lambda r:np.sqrt(np.maximum(1-r*r,0)); I=lambda r:1-u1*(1-mu(r))-u2*(1-mu(r))**2; mid=np.r_[0.,.5*(e[1:]+e[:-1])]; Iv=I(np.r_[mid,1.]); w=-(np.diff(Iv)); w[-1]+=I(1.)   # weight of each disc radius e
    num=np.zeros_like(z); den=(w*e*e).sum()
    near=z<1+k; zz=z[near]; s=np.zeros_like(zz)
    for r,ww in zip(e,w): s+=ww*r*r*overlap(zz/r,k/r) if r>k else 0
    num[near]=s; return 1-num/den
import functools
def zof(t,P,T0,aR,b): ph=2*np.pi*((t-T0)/P-np.round((t-T0)/P)); z=np.sqrt((aR*np.sin(ph))**2+(b*np.cos(ph))**2); return np.where(np.cos(ph)>0,z,9)
def model(p,t,ex):
    k,b,rho,q1,q2,dP,dT=p; aR=(rho*((P0+dP)/365.25)**2)**(1/3)*215.03; zg=np.linspace(0,1+k+.02,180); u1,u2=2*np.sqrt(q1)*q2,np.sqrt(q1)*(1-2*q2); fg=flux(zg,k,u1,u2); n=1 if ex<250 else(5 if ex<900 else 11); o=0
    for d in(np.arange(n)-(n-1)/2)/n*ex/86400: o=o+np.interp(zof(t+d,P0+dP,T00+dT,aR,b),zg,fg,right=1.)
    return o/n
def load():
    S={}
    for f in sorted(glob.glob(f'tess/{tic}_*.fits')):
        h=fits.open(f); nm=f.split('_')[1]; s=h[0].header.get('SECTOR'); 
        if s is None: continue
        d=h[1].data; N=h[1].columns.names; t=d['TIME'].astype(float)
        if nm=='QLP': y=d['KSPSAP_FLUX' if 'KSPSAP_FLUX' in N else 'DET_FLUX'].astype(float); Q=d['QUALITY']&0xffff
        else: y=d['PDCSAP_FLUX'].astype(float); Q=d['QUALITY']
        g=(Q==0)&np.isfinite(t)&np.isfinite(y); t,y=t[g]+2457000,y[g]; y/=np.median(y); ex=np.median(np.diff(t))*86400
        if only: 
            if (only[0]=='QLP')!=(nm=='QLP'): continue
        elif nm=='QLP' and glob.glob(f'tess/{tic}_*SPOC_{s:03d}.fits'): continue
        if nm=='TESS-SPOC' and glob.glob(f'tess/{tic}_SPOC_{s:03d}.fits'): continue
        S[(s,nm)]=(t,y,ex)
    return S
if __name__=='__main__':
    S=load(); W=[]; h=dur/24/2
    for (s,nm),(t,y,ex) in S.items():
        sd=1.4826*np.median(abs(np.diff(y)))/2**.5
        for n in range(int(np.floor((t[0]-T00)/P0)),int(np.ceil((t[-1]-T00)/P0))+1):
            c=T00+n*P0; g=abs(t-c)<h*3.2; oot=g&(abs(t-c)>h*1.12); i=g&(abs(t-c)<h)
            if i.sum()*ex/86400<.8*2*h or (oot&(t<c)).sum()*ex/86400<h*.8 or (oot&(t>c)).sum()*ex/86400<h*.8: continue
            co=np.polyfit((t[oot]-c),y[oot],1); r=y[oot]-np.polyval(co,t[oot]-c); ok=np.ones(g.sum(),bool); q=y[g]-np.polyval(co,t[g]-c); ok&=q<4.5*sd; ok&=~((abs(t[g]-c)>h*1.12)&(abs(q)>4.5*sd)); W.append((s,nm,n,t[g][ok],y[g][ok],ex,np.std(r[abs(r)<4.5*sd]),c))
    if len(W)<1: raise SystemExit('no dips')
    def res(p,W=W):
        if not(0<p[0]<.3 and 0<=p[1]<1.05 and p[2]>0.01 and 0<p[3]<1 and 0<p[4]<1): return None
        o=[]
        for s,nm,n,t,y,ex,sd,c in W:
            m=model(p,t,ex); B=np.c_[m,m*(t-c)/h]; o.append((y-B@np.linalg.lstsq(B,y,rcond=None)[0])/sd)
        return o
    q10,q20=(u10+u20)**2,.5*u10/(u10+u20)
    def lp(p,W=W):
        o=res(p,W)
        if o is None: return -np.inf
        L=-.5*sum((x*x).sum() for x in o)-.5*((p[3]-q10)/.1)**2-.5*((p[4]-q20)/.1)**2
        return L if free else L-.5*((p[2]-rho0)/erho)**2
    # bin each dip to ~4 min for speed
    def bn(w):
        s,nm,n,t,y,ex,sd,c=w
        if ex>250: return w
        m=int(round(240/ex)); N=len(t)//m*m; gap=np.ptp(t[:N].reshape(-1,m),1)<1.6*m*ex/86400; return (s,nm,n,t[:N].reshape(-1,m).mean(1)[gap],y[:N].reshape(-1,m).mean(1)[gap],240.,sd/m**.5,c)
    W=[bn(w) for w in W]; lp_=lambda p:lp(p,W)
    rng=np.random.default_rng(int(1)); nd=7; x0=np.array([.05 if sys.argv[1]=='1036' else .074,.5 if sys.argv[1]=='1036' else .8,rho0,q10,q20,0,0]); sc=np.array([.001,.08,erho*.6,.05,.05,2e-6,5e-4]); nw=20; X=x0+rng.standard_normal((nw,nd))*sc; L=np.array([lp_(x) for x in X]); ch=[]; import time; t1=time.time(); lim=float([a[1:] for a in sys.argv if a[0]=='T'][0]) if any(a[0]=='T' for a in sys.argv) else 80; it=0
    while time.time()-t1<lim:
        for h_ in(0,1):
            A=np.arange(nw)%2==h_; I=np.where(A)[0]; J=np.where(~A)[0]
            for i in I:
                j,k_=rng.choice(J,2,replace=False)
                if rng.random()<.5: z=(1+rng.random())**2/2; y=X[j]+z*(X[i]-X[j]); lf=(nd-1)*np.log(z)
                else: y=X[i]+(X[j]-X[k_])*(2.38/np.sqrt(2*nd) if rng.random()<.9 else 1.)+rng.standard_normal(nd)*sc*1e-3; lf=0
                l=lp_(y)
                if np.log(rng.random())<l-L[i]+lf: X[i],L[i]=y,l
        ch.append(X.copy()); it+=1
    ch=np.array(ch); H=ch[len(ch)//3:]; n2=len(H)//2; F=H.reshape(-1,nd); b=F[np.argmax([lp_(x) for x in X]) if 0 else 0]
    best=X[L.argmax()]; o=res(best,W); c2=sum((x*x).sum() for x in o); nn=sum(len(x) for x in o); q=lambda x:np.percentile(x,[15.87,50,84.13])
    print(sys.argv[1:],'sectors',sorted({(w[0],w[1]) for w in W}),'dips',len(W),'points',nn,'chi2/n %.2f'%(c2/nn),'steps',it,'halves k %.5f %.5f'%(np.median(H[:n2,:,0]),np.median(H[n2:,:,0])))
    k=F[:,0]; a=q(k); print('k %.4f (%.4f-%.4f)  b %.2f (%.2f-%.2f)  rho %.3f (%.3f-%.3f) Suns'%(a[1],a[0],a[2],*q(F[:,1])[[1,0,2]],*q(F[:,2])[[1,0,2]]),'dP %.6f dT %.4f'%(np.median(F[:,5]),np.median(F[:,6])))
    r=k[rng.integers(0,len(k),40000)]*rng.normal(RS,eR,40000)*109.076; print('radius with star %.3f+-%.3f: %.2f (%.2f-%.2f) Earths'%(RS,eR,*q(r)[[1,0,2]]))
    import csv as _c; np.save(f'chain_{"_".join(sys.argv[1:])}.npy',F[::5])
