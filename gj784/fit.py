"""GJ 784 b: every number of the README from the tables in this folder.   python3 gj784/fit.py   (about 30 seconds; needs numpy and pandas)"""
import numpy as np,pandas as pd,os
H=os.path.dirname(os.path.abspath(__file__))+'/'; rd=lambda f:pd.read_csv(H+f); REF=2459500.; tau=2*np.pi
# ---------- velocities ----------
def base(d):
    x=(d.bjd-d.bjd.mean())/np.ptp(d.bjd); Z=[(d.set==s)*1. for s in sorted(d.set.unique())]+[x,x*x]
    if d.earth_motion.notna().sum()>=10: Z.append(d.earth_motion.fillna(0))
    return np.array(Z).T
def jitter(d,X):
    """extra scatter per data set, so that each set has chi-square equal to its number of free nights"""
    j=np.full(len(d),1.5); v=d.velocity_m_s.values; e=d.error_m_s.values
    for _ in range(25):
        W=1/np.hypot(e,j); r=v-X@np.linalg.lstsq(X*W[:,None],v*W,rcond=None)[0]; n=j.copy()
        for s in d.set.unique():
            m=(d.set==s).values; dof=max(m.sum()-X.shape[1]*m.mean(),2); lo,hi=0.,60.
            for _ in range(30):
                c=(lo+hi)/2; lo,hi=(c,hi) if (r[m]**2/(e[m]**2+c*c)).sum()>dof else (lo,c)
            n[m]=lo
        if abs(n-j).max()<1e-3: break
        j=n
    return j
def lsq(X,v,s): W=1/s; A=X*W[:,None]; C=np.linalg.pinv(A.T@A); b=C@(A.T@(v*W)); r=(v-X@b)*W; return b,C,-.5*r@r
def wave(t,P): w=tau*(np.asarray(t)-REF)/P; return np.c_[np.sin(w),np.cos(w)]
def size(b,C): K=np.hypot(*b); u=b/K; return K,np.sqrt(u@C@u)
earths=lambda K,P,M=.60:K/.0894583*(P/365.25)**(1/3)*M**(2/3)
def main_fit(d):
    Z=base(d); v=d.velocity_m_s.values; s=np.hypot(d.error_m_s,jitter(d,np.c_[Z,wave(d.bjd,6.6585)])).values; g=1/6.6585+np.linspace(-.4,.4,321)/np.ptp(d.bjd); R=[lsq(np.c_[Z,wave(d.bjd,1/f)],v,s) for f in g]; L=np.array([r[2] for r in R]); p=np.exp(L-L.max()); p/=p.sum(); i=L.argmax(); eP=np.sqrt((p*(1/g-(p/g).sum())**2).sum()); b,C,_=R[i]; return 1/g[i],eP,b[-2:],C[-2:,-2:]
# ---------- test A: CRIRES+ ----------
def best_jitter(A,v,e):
    o=None
    for s in np.r_[0,np.geomspace(.2,15,60)]:
        W=1/(e*e+s*s); C=np.linalg.inv((A*W[:,None]).T@A); b=C@(A.T@(W*v)); r=v-A@b; L=-.5*(r*r*W).sum()+.5*np.log(W).sum()
        if o is None or L>o[3]: o=(b,C,s,L)
    return o
def crires():
    c=rd('crires_points.csv'); m=-c.velocity_m_s.sum()/35   # 35 more points of 17 Aug 2021 lie on top of each other; the plotted mean of all 76 is zero
    g=c.groupby(np.floor(c.bjd-.3)); n=pd.DataFrame(dict(t=g.bjd.mean(),v=g.velocity_m_s.mean(),e=g.error_m_s.apply(lambda x:np.sqrt((x**2).sum())/len(x)))); return pd.concat([n,pd.DataFrame(dict(t=[2459443.65],v=[m],e=[5.34/35**.5]))]).sort_values('t').reset_index(drop=True)
def test_A(n,ab,K,eK,say=print):
    o=np.ones(len(n)); u=wave(n.t,6.65855)@ab/K; b,C,s,L=best_jitter(np.c_[u,o],n.v.values,n.e.values); k,ek=b[0],C[0,0]**.5; j=np.hypot(ek,eK); v='PASS' if k>=3*ek and abs(k-K)<=2*j else 'FAIL' if k+2*ek<2.5 else 'UNDECIDED'; say('  swing along the predicted curve %.2f +- %.2f m/s, %.1f joint errors from %.2f: %s'%(k,ek,abs(k-K)/j,K,v)); return k,ek,L
# ---------- tests C and D: our own CRIRES+ velocities ----------
def reml(A,v,e):
    """straight fit with a free extra scatter"""
    def L(s): w=1/(e*e+s*s); H=(A*w[:,None]).T@A; b=np.linalg.solve(H,A.T@(w*v)); r=v-A@b; return .5*(w*r*r).sum()-.5*np.log(w).sum()+.5*np.linalg.slogdet(H)[1],b,np.linalg.inv(H)
    s=min(np.linspace(0,20,2001),key=lambda s:L(s)[0]); return *L(s)[1:],s
def test_CD(n,name,K=4.94,eK=.68):
    t,v,e=n.bjd_tdb.values,n.velocity_ms.values,n.error_ms.values; o=np.ones(len(t)); cv=lambda t:wave(t,6.65855)@np.array([-2.867,4.027])/K; b,C,s=reml(np.c_[o,cv(t)],v,e); k,ek=b[1],C[1,1]**.5; j=np.hypot(ek,eK); ok='PASS' if k>=3*ek and abs(k-K)<2*j else 'FAIL' if k+2*ek<2.5 else 'UNDECIDED'
    s0=reml(o[:,None],v,e)[2]; w=1/(e*e+s0*s0); g=np.random.default_rng(1); Q=g.uniform(1/40,1/2,2000); ph=g.uniform(0,tau,2000); f=lambda c:np.linalg.solve((np.c_[o,c]*w[:,None]).T@np.c_[o,c],np.c_[o,c].T@(w*v))[1]; c=sum(f(np.cos(tau*(t-REF)*q+h))>=f(cv(t)) for q,h in zip(Q,ph))
    print('  %-28s %2d nights: swing %.2f +- %.2f m/s, %.2f times its error, %.1f joint errors from %.2f: %s; %d of 2,000 random curves give as much'%(name,len(t),k,ek,k/ek,abs(k-K)/j,K,ok,c)); return k,ek
# ---------- test B: Gaia ----------
def share(t,Y,F):
    """share of the scatter explained by a sine, for many series at once"""
    Y=np.atleast_2d(Y); Y=Y-Y.mean(1,keepdims=True); S=(Y**2).sum(1); o=np.empty((len(F),len(Y)))
    for i,f in enumerate(F): A=np.c_[np.cos(tau*f*t),np.sin(tau*f*t)]; Q=np.linalg.qr(A-A.mean(0))[0]; o[i]=((Y@Q)**2).sum(1)/S
    return o
def spin(q,n,rng): t=q.bjd.values-q.bjd.min(); y=q.brightness_ppt.values; F=np.arange(1/40,1/10,1/(8*np.ptp(t))); z=share(t,y,F)[:,0]; m=share(t,np.array([rng.permutation(y) for _ in range(n)]),F).max(0); return F,z,(m>=z.max()).sum()
def sine(q,P): t=q.bjd.values-q.bjd.min(); y=q.brightness_ppt.values; A=np.c_[np.cos(tau*t/P),np.sin(tau*t/P),np.ones(len(t))]; b=np.linalg.lstsq(A,y,rcond=None)[0]; r=y-A@b; C=(r@r)/(len(t)-3)*np.linalg.inv(A.T@A); return np.hypot(*b[:2]),np.sqrt((C[0,0]+C[1,1])/2)
if __name__=='__main__':
    d=rd('nights.csv'); P,eP,ab,C=main_fit(d); K,eK=size(ab,C); print('ALL VELOCITIES: %d nightly values on %d nights\n  period %.5f +- %.5f d, swing %.2f +- %.2f m/s, at least %.1f +- %.1f Earths'%(len(d),len(set(np.floor(d.bjd-.2))),P,eP,K,eK,earths(K,P),earths(eK,P)))
    for s in d.set.unique():
        q=d[d.set==s].reset_index(drop=True); Z=base(q) if len(q)>6 else np.ones((len(q),1)); X=np.c_[Z,wave(q.bjd,P)]; b,c,_=lsq(X,q.velocity_m_s.values,np.hypot(q.error_m_s,jitter(q,X)).values); print('  %-26s %3d nights  %.2f +- %.2f'%(s,len(q),*size(b[-2:],c[-2:,-2:])))
    Z=base(d); X=np.c_[Z,wave(d.bjd,3*P),wave(d.bjd,1.5*P),wave(d.bjd,P)]; b,c,_=lsq(X,d.velocity_m_s.values,np.hypot(d.error_m_s,jitter(d,X)).values); z=Z.shape[1]; print('  fitted together: '+', '.join('%.2f d: %.2f +- %.2f'%(p,*size(b[z+2*i:z+2*i+2],c[z+2*i:z+2*i+2,z+2*i:z+2*i+2])) for i,p in enumerate((3*P,1.5*P,P))))
    q=d[d.set.str.startswith('ESPRESSO')].reset_index(drop=True); O=np.array([(q.set==s)*1. for s in q.set.unique()]).T; w=tau*(q.bjd-2459100)/6.65870; s=np.hypot(q.error_m_s,jitter(q,np.c_[O,np.sin(w),np.cos(w)])).values; sg=lambda P:(lambda r:(r[0][0],r[1][0,0]**.5))(lsq(np.c_[np.sin(tau*(q.bjd-2459100)/P+np.radians(93.5)),O],q.velocity_m_s.values,s)); k,ek=sg(6.65870); R=np.random.default_rng(3).uniform(1/200,1/1.1,2000)
    print('ESPRESSO TEST (rules/espresso-prediction.md)\n  swing along the predicted curve %.2f +- %.2f m/s, %d of 2,000 random periods as good: %s'%(k,ek,(h:=sum(a/b>=k/ek for a,b in (sg(1/x) for x in R))),'PASS' if k/ek>=3 and abs(k-5.22)<2.5*np.hypot(ek,.82) and h<20 else 'not passed'))
    n=crires(); print('TEST A, CRIRES+ (PREDICTION.md): %d nights'%len(n)); A0=np.array([-2.867,4.027]); k,ek,L=test_A(n,A0,4.94,.68); rng=np.random.default_rng(1); c=0
    for _ in range(2000): p=1/rng.uniform(1/20,1/2); h=rng.uniform(0,tau); r=best_jitter(np.c_[np.cos(tau/p*(n.t-REF)+h),np.ones(len(n))],n.v.values,n.e.values); c+=(r[0][0]>0)&(r[3]>=L)
    print('  random periods and phases as good: %d of 2,000'%c); print('  without 17 August 2021:',end=''); test_A(n[abs(n.t-2459443.65)>.01],A0,4.94,.68); print('  every night with the same weight:',end=''); test_A(n.assign(e=5.),A0,4.94,.68)
    g=lambda m,s:np.exp(-.5*((k-m)/np.hypot(ek,s))**2)/np.hypot(ek,s); print('  a swing of 4.94 +- 0.68 is %.0f times less likely than one of 2.5, and %.0f times less likely than none'%(g(2.5,0)/g(4.94,.68),g(0,0)/g(4.94,.68)))
    n=rd('crires/nights.csv'); new=n.in_2025_paper_period.eq('no'); print('TESTS C AND D, our own CRIRES+ velocities (PREDICTION-2.md)'); k,ek=test_CD(n,'C, all nights'); test_CD(n[new],'D, nights no paper has used'); test_CD(n[~new],'(the other nights)'); n2=rd('crires/nights_corrected.csv'); print(' with the correction found after the freeze'); k,ek=test_CD(n2,'C, all nights'); test_CD(n2[new],'D, nights no paper has used')
    w=1/np.array([eK,ek])**2; m=(w*np.array([K,k])).sum()/w.sum(); em=w.sum()**-.5; print('  average with the %d nights above: %.2f +- %.2f m/s, at least %.1f +- %.1f Earths'%(len(set(np.floor(d.bjd-.2))),m,em,earths(m,P),earths(em,P)))
    y=rd('gaia_visits.csv'); rng=np.random.default_rng(2); F,z,m=spin(y,2000,rng); i=z.argmax(); near=abs(1/F-19.976)<.25; print('TEST B, Gaia DR4 brightness (PREDICTION.md): %d visits\n  strongest period %.2f d (%.0f%% of the scatter), %d of 2,000 shuffled series as strong: %s'%(len(y),1/F[i],100*z[i],m,'AGAINST the planet' if near[i] and m<20 else 'FOR the planet' if m<20 else 'NO INFORMATION'))
    for p in (1/F[i],19.976): print('  brightness swing at %.2f d: %.2f +- %.2f parts per thousand'%(p,*sine(y,p)))
    for s,q in rd('gaia_comparison_stars.csv').groupby('gaia_source_id'): f,x,m=spin(q,200,rng); print('  comparison star %d (G %.2f): strongest %.2f d, %d of 200 shuffles as strong, scatter %.1f'%(s,q.g_mag.iloc[0],1/f[x.argmax()],m,q.brightness_ppt.std()))
    o=rd('57_candidates.csv'); print('57 CANDIDATES'); print(pd.crosstab(o.nasa_planet.map({'yes':'on the NASA list','no':'not on the NASA list'}),o.verdict).to_string())
