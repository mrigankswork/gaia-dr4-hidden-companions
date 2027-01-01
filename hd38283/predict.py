"""Fit the published velocities from the Anglo-Australian Telescope (AAT) alone, predict what HARPS should see, compare with no planet.
Run inside this folder:  python3 predict.py <circ|ecc|two> <tinney2011|wittenmyer2013>   (about half a minute each)"""
import sys,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
def nightly(g,col='mlc'):   # weighted nightly means; mlc = SERVAL velocities, drs = ESO pipeline
    v,e='RV_%s_nzp'%col,'e_RV_%s_nzp'%col; g=g[(g[v].abs()<9e4)&(g[e]>0)].copy(); g=g[g[e]<=5*g[e].median()]; g['n']=np.floor(g.BJD-.7); g['w']=1/g[e]**2
    return g.groupby('n').apply(lambda q:pd.Series(dict(t=(q.BJD*q.w).sum()/q.w.sum(),v=(q[v]*q.w).sum()/q.w.sum(),e=max(q.w.sum()**-.5,.3))),include_groups=False)[['t','v','e']].values.T
SET=sys.argv[2] if len(sys.argv)>2 else 'tinney2011'; A=np.loadtxt('aat_%s.csv'%SET,delimiter=',',skiprows=1).T; ta,va,ea=A; T0=2452500.; rng=np.random.default_rng(3); J=np.exp(np.linspace(np.log(.3),np.log(20),40))
def kep(t,P,e,w,M0):   # broadcast over samples (S,1) and times (N,)
    M=(2*np.pi*(t-T0)/P+M0)%(2*np.pi); E=M+e*np.sin(M)
    for _ in range(12): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.cos(nu+w)+e*np.cos(w)
def curve(th,t,m):
    c=[x[:,None] for x in th.T]
    if m=='ecc': P,K,h,k,M0=c[:5]; e=np.clip(h*h+k*k,0,.95); w=np.arctan2(h,k); return K*kep(t,P,e,w,M0-w)   # h,k = sqrt(e) sin w, cos w; M0 is mean longitude
    if m=='circ': P,K,M0=c[:3]; return K*np.cos(2*np.pi*(t-T0)/P+M0)
    P,K,M0,P2,K2,M2=c[:6]; return K*np.cos(2*np.pi*(t-T0)/P+M0)+K2*np.cos(2*np.pi*(t-T0)/P2+M2)
def like(t,v,e,c,lj=None):   # zero point integrated out, jitter given (fit) or integrated out (prediction)
    def L(j): w=1/(e*e+j*j); W=w.sum(-1); r=v-c; m=(w*r).sum(-1)/W; return -.5*(w*(r-m[...,None])**2).sum(-1)+.5*np.log(w).sum(-1)-.5*np.log(W)
    if lj is not None: return L(np.exp(lj)[:,None])
    X=np.array([L(j) for j in J]); M=X.max(0); return M+np.log(np.exp(X-M).mean(0))
NP={'ecc':5,'circ':3,'two':6}
def prior(th,m):
    ok=(th[:,0]>330)&(th[:,0]<400)&(th[:,1]>0)&(th[:,1]<60)&(th[:,-1]>np.log(.3))&(th[:,-1]<np.log(20))
    if m=='ecc': ok&=(th[:,2]**2+th[:,3]**2<.9)
    if m=='two': ok&=(th[:,3]>115)&(th[:,3]<128)&(th[:,4]>0)&(th[:,4]<40)
    return ok
def sample(m,n=6000,W=80,seed=1):
    rng=np.random.default_rng(seed); s0={'ecc':[363.2,10.,.3,.3,0.],'circ':[363.5,9.,0.],'two':[363.2,8.9,0.,121.3,4.2,0.]}[m]; best=None
    for _ in range(4000):   # rough start: best of many random phases
        q=np.array(s0+[np.log(3.5)]); q[0]+=rng.normal(0,2)
        if m=='ecc': ee,w=rng.uniform(0,.7),rng.uniform(0,2*np.pi); q[2:4]=ee**.5*np.sin(w),ee**.5*np.cos(w); q[4]=rng.uniform(0,2*np.pi)
        else: q[2]=rng.uniform(0,2*np.pi)
        if m=='two': q[5]=rng.uniform(0,2*np.pi); q[3]+=rng.normal(0,.5)
        l=like(ta,va,ea,curve(q[None],ta,m),q[None,-1])[0]
        if best is None or l>best[0]: best=(l,q)
    d=len(best[1]); th=best[1]+rng.normal(0,1e-2,(W,d)); f=lambda th:np.where(prior(th,m),like(ta,va,ea,curve(th,ta,m),th[:,-1]),-np.inf); l=f(th); out=[]
    for it in range(n):
        for s in(0,1):
            a=np.arange(W)%2==s; o=th[~a]; z=((rng.random(a.sum())+1)**2)/2; y=o[rng.integers(len(o),size=a.sum())]; y=y+z[:,None]*(th[a]-y); ly=f(y); u=np.log(rng.random(a.sum()))<(d-1)*np.log(z)+ly-l[a]; x=th[a]; x[u]=y[u]; th[a]=x; q=l[a]; q[u]=ly[u]; l[a]=q
        if it>n//3 and it%20==0: out.append(th.copy())
    return np.concatenate(out),best
def harps(which):
    g=pd.read_csv('harps.csv'); g['drs']=g.RV_drs_nzp; g=g[g.drs>0] if which=='drs' else g; col='drs' if which=='drs' else 'mlc'; t,v,e=nightly(g,col); return t,v-np.median(v),e
def lnB(t,v,e,C): l=like(t,v,e,C); m=l.max(); return m+np.log(np.exp(l-m).mean())-like(t,v,e,np.zeros((1,len(t))))[0]
if __name__=='__main__':
    m=sys.argv[1]; S,best=sample(m); np.save('post_%s_%s.npy'%(m,SET),S); q=lambda x:'%.2f +- %.2f'%(np.median(x),np.diff(np.quantile(x,[.16,.84]))[0]/2)
    print('==',SET,len(ta),m,len(S),'samples | P',q(S[:,0]),'K',q(S[:,1]),('e '+q(S[:,2]**2+S[:,3]**2)) if m=='ecc' else ('P2 '+q(S[:,3])+' K2 '+q(S[:,4])) if m=='two' else '','jitter',q(np.exp(S[:,-1])))
    r=va-curve(best[1][None],ta,m)[0]; print('   AAT rms about best start %.2f'%np.std(r-np.average(r,weights=1/(ea**2+9))))
    for which in('mlc','drs'):
        t,v,e=harps(which); C=curve(S,t,m); B=lnB(t,v,e,C); sw=C.std(1); print('  ',which,'nights',len(t),'scatter %.2f'%v.std(),'predicted scatter %.1f (%.1f to %.1f)'%tuple(np.quantile(sw,[.5,.025,.975])),'| ln(no planet : planet) = %.1f'%-B,end=' ')
        mo=np.floor((t-t[0])/30.4).astype(int); print('| months left out: %.1f to %.1f'%tuple(np.sort([-lnB(t[mo!=k],v[mo!=k],e[mo!=k],C[:,mo!=k]) for k in np.unique(mo)])[[0,-1]]),end=' ')
        P=[lnB(t,rng.permutation(v)+C[i],e,C) for i in rng.integers(len(S),size=300)]; print('| power: share of fake planets with ln > 5: %.2f, > 3: %.2f'%(np.mean(np.array(P)>5),np.mean(np.array(P)>3)),flush=True)
