"""HD 108236: how hard do its five transiting planets pull the star?   python3 hd108236/fit.py [main|checks|alt|free]
Periods and transit times are fixed to published values, orbits are circles, K may come out negative. Each instrument and season has its own zero point and each instrument its own extra scatter. Spots are a quasi-periodic Gaussian process shared by all telescopes. Uses only the CSV files in this folder."""
import csv,os,sys,numpy as np; from scipy.linalg import cho_factor,cho_solve,cholesky,solve_triangular; from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); PL=[('b',3.795963,2458773.2964),('c',6.203449,2458770.90586),('d',14.175685,2458769.79682),('e',19.590025,2458782.46935),('f',29.54115,2458793.2786)]; MS,EMS=.869,.05
def read(p,cols,scale=1.):
    R=[r for r in csv.DictReader(open(f'{HERE}/{p}')) if r.get('usable','1')=='1']; t,v,s=(np.array([float(r[c]) for r in R]) for c in cols); return t,v*scale,s*scale
def harps(p='harps_template.csv'): t,v,s=read(p,('bjd_tdb','velocity_km_s','error'),1000.); k=(abs(v-np.median(v))<20)&(s<4*np.median(s)); t,v,s=t[k],v[k],s[k]; return night(t,v,s,np.where(t<2459000,'H1','H2'))
def espresso(cols=('bjd','rv','rv_err')):
    t,v,s=read('espresso.csv',cols); k=(abs(v-np.median(v))<90)&(s<5*np.median(s))&~((t>2459500)&(t<2460300)); t,v,s=t[k],v[k],s[k]; return night(t,v,s,np.where(t<2459500,'E1',np.where(t<2460600,'E2','E3')))   # drops one bad exposure and the only one from 2023, which would need a zero point of its own
def pfs(): t,v,s=read('pfs_teske2021.csv',('bjd','rv','rv_err')); return t,v-np.median(v),s,np.array(['P']*len(t))
def night(t,v,s,b):
    n=np.floor(t-.2); o=[]
    for u in dict.fromkeys(zip(n,b)): k=(n==u[0])&(b==u[1]); w=1/s[k]**2; o.append(((t[k]*w).sum()/w.sum(),(v[k]*w).sum()/w.sum(),w.sum()**-.5,u[1]))
    return tuple(np.array(x) for x in zip(*o))
join=lambda *a:tuple(np.concatenate(x) for x in zip(*a)); mass=lambda K,P,M=MS:K/(.08947*M**(-2/3)*(P/365.25)**(-1/3)); wave=lambda t,P,T:-np.sin(2*np.pi*(t-T)/P); zero=lambda b:np.array([(b==u)*1. for u in np.unique(b)]).T
def fit(d,spots=True):
    t,v,s,b=d; I=np.array([x[0] for x in b]); U=list(np.unique(I)); n1=len(U); D=t[:,None]-t[None,:]; Z=zero(b); A=np.c_[Z,np.array([wave(t,P,T) for _,P,T in PL]).T]; no=Z.shape[1]
    def f(q,full=False):
        j=np.exp(q[[U.index(i) for i in I]]); C=np.diag(s*s+j*j); pr=.5*((q[:n1]/2)**2).sum()
        if spots: a,l,g,P=np.exp(q[n1:]); C=C+a*a*np.exp(-D**2/(2*l*l)-np.sin(np.pi*D/P)**2/(2*g*g)); pr+=.5*q[n1]**2+.5*((q[n1+1]-np.log(40))/.8)**2+.5*((q[n1+2]-np.log(.45))/.4)**2+(0 if 5<P<60 else 1e6)
        try: c=cho_factor(C,lower=True)
        except Exception: return 1e9
        X=cho_solve(c,A); M=A.T@X; m=np.linalg.solve(M,X.T@v); r=v-A@m; L=.5*r@cho_solve(c,r)+np.log(np.diag(c[0])).sum()+.5*np.linalg.slogdet(M)[1]+pr; return (L,m,np.linalg.inv(M),C) if full else L
    q0=np.r_[np.full(n1,.4),[1.03,3.33,-1.08,3.08] if spots else []]; o=minimize(f,q0,method='Nelder-Mead',options=dict(maxiter=4000,maxfev=2500,xatol=.02,fatol=.02)); L,m,V,C=f(o.x,True); return dict(L=-L,K=m[no:],e=np.sqrt(np.diag(V))[no:],q=np.exp(o.x),C=C,no=no,A=A,V=V)
def show(n,o): print('%-36s'%n,' '.join('%s %.2f+-%.2f'%(p[0],k,e) for p,k,e in zip(PL,o['K'],o['e'])),flush=True)
def lin(d,o):   # noise fixed at its best fit: everything else is a linear fit
    W=cholesky(o['C'],lower=True); wh=lambda A:solve_triangular(W,A,lower=True); y=wh(d[1])
    def g(B): q=np.linalg.lstsq(B,y,rcond=None)[0]; r=y-B@q; return q,r@r,np.linalg.pinv(B.T@B)
    return wh,g
if __name__=='__main__':
    w=sys.argv[1] if len(sys.argv)>1 else 'main'; H,E,P_=harps(),espresso(),pfs(); d=join(H,E,P_); t=d[0]
    if w=='main': print('nights',len(H[0]),len(E[0]),len(P_[0])); show('HARPS alone',fit(H)); show('ESPRESSO alone',fit(E)); show('PFS alone',fit(P_)); show('HARPS + ESPRESSO',fit(join(H,E)))
    if w=='alt': show('all, no spot model',fit(d,False)); show('all, HARPS by line list',fit(join(harps('harps_linelist.csv'),E,P_))); show('all, ESPRESSO by the ESO pipeline',fit(join(H,espresso(('bjd','drs_rv','drs_err')),P_))); m=np.median(t); [show(n,fit(tuple(x[k] for x in d))) for n,k in (('first half',t<=m),('second half',t>m))]
    if w in('main','checks','free'): o=fit(d); show('all three telescopes',o); print('extra scatter per telescope, spots (m/s, days, shape, rhythm in days):',o['q'].round(2)); wh,g=lin(d,o); A=wh(o['A']); no=o['no']; q,c0,V=g(A)
    if w=='checks':
        rng=np.random.default_rng(11)
        for i,(n,P,T) in enumerate(PL):
            B=np.delete(A,no+i,1); cb=g(B)[1]; gain=(cb-c0)/2; col=lambda p,u:wh(wave(t,p,u)[:,None]); same=[]
            for u in rng.random(1000): x,c,_=g(np.c_[B,col(P,T+u*P)]); same.append(x[-1]>0 and (cb-c)/2>=gain)
            x,_,Vf=g(np.c_[B,col(P,T),col(P,T+P/4)]); K=np.hypot(x[-1],x[-2]); ph=np.arctan2(x[-1],x[-2])/(2*np.pi); J=np.array([-x[-1],x[-2]])/K**2/(2*np.pi); ep=(J@Vf[-2:,-2:]@J)**.5; z=[]
            while len(z)<4000:
                p=P*np.exp(rng.uniform(-.5,.5))
                if any(abs(p/r[1]-1)<.03 for r in PL): continue
                x,c,_=g(np.c_[A,col(p,T+rng.random()*p)]); z.append((x[-1],(c0-c)/2))
            z=np.array(z); k=q[no+i]; e=max(z[:,0].std(),V[no+i,no+i]**.5); m=mass(k,P); print('%s K %.2f +- %.2f (fit %.2f, wrong orbits %.2f) = %.1f sigma | wrong orbits that fit as well: %d of 4000 | rule 5 as written: %.3f | free transit time lands %.1f +- %.1f h away | mass %.2f +- %.2f, 95%% limit %.1f'%(n,k,e,V[no+i,no+i]**.5,z[:,0].std(),k/e,((z[:,1]>=gain)&(z[:,0]>0)).sum(),np.mean(same),ph*P*24,ep*P*24,m,m*np.hypot(e/k,EMS/MS*2/3),mass(max(k,0)+1.645*e,P)),flush=True)
    if w=='free':
        f=np.arange(1/80,1/1.6,1/(5*np.ptp(t))); B=A[:,:no]; cb=g(B)[1]; a=t-t[0]; X=lambda x:wh(np.c_[np.sin(2*np.pi*x*a),np.cos(2*np.pi*x*a)])
        for step in (1,2,3): G=np.array([(cb-g(np.c_[B,X(x)])[1])/2 for x in f]); i=G.argmax(); print('search without transits, step %d: %.3f days (gain %.1f)'%(step,1/f[i],G[i]),flush=True); B=np.c_[B,X(f[i])]; cb=g(B)[1]
