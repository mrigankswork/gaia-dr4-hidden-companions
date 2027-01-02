"""exploratory (after CYCLE-TEST): does HD 823 have an activity cycle, and how much speed does it add?"""
import numpy as np,pandas as pd; exec(open('resid823.py').read().split("fr=np.arange(")[0]); rng=np.random.default_rng(5)
M=pd.read_csv('activity823.csv'); gg=sorted(M.g.unique()); ZZ=np.array([(M.g==a)*1. for a in gg]).T; tt=M.t.values-57000; per=np.geomspace(700,9000,700)
def scan(y,w,ok):
    o=[]; 
    for P in per:
        X=np.c_[ZZ,np.cos(TAU*tt/P),np.sin(TAU*tt/P)]; A=X[ok]*w[ok,None]; b,*_=np.linalg.lstsq(A,y[ok]*w[ok],rcond=None); o.append((((y[ok]*w[ok]-A@b)**2).sum(),*b[-2:]))
    return np.array(o)
CUR={}
for c in('S','Ha6','Ha'):
    y=M[c].values; ok=np.ones(len(y),bool)
    for _ in range(4): b=np.linalg.lstsq(ZZ[ok],y[ok],rcond=None)[0]; r0=y-ZZ@b; ok=abs(r0)<4*1.4826*np.median(abs(r0[ok]))
    sd=M.g.map({a:1.4826*np.median(abs(r0[ok&(M.g==a)])) for a in gg}).values; w=1/sd; c0=((r0[ok]*w[ok])**2).sum(); o=scan(y,w,ok); i=o[:,0].argmin(); g=.5*(c0-o[i,0]); i2=abs(per-5320).argmin(); G=[]
    for _ in range(60):
        q=np.arange(len(y)); 
        for a in gg: m=np.where(ok&(M.g==a).values)[0]; q[m]=rng.permutation(m)
        G.append(.5*(c0-scan((ZZ@b)+r0[q],w,ok)[:,0].min()))
    print(f'{c}: n {ok.sum()} best {per[i]:.0f} d ({per[i]/365.25:.1f} yr), gain {g:.1f}, shuffles max {max(G):.1f}; gain at planet period {.5*(c0-o[i2,0]):.1f}; swing {np.hypot(*o[i,1:])/np.mean(y[ok])*100:.1f} %, 2nd peaks',[(round(per[j]),round(.5*(c0-o[j,0]),1)) for j in range(1,len(per)-1) if o[j,0]<o[j-1,0] and o[j,0]<o[j+1,0] and .5*(c0-o[j,0])>.5*g]); CUR[c]=(per[i],o[i,1:]/np.hypot(*o[i,1:]))
def show(n,ex):
    q2,c2=fit(v,sg,ex); k=0 if ex is None else ex.shape[1]; B=B0 if ex is None else np.c_[B0,ex]; p=p0 if ex is None else np.r_[p0,np.full(k,1e4)]; W=1/sg; A=np.vstack([B*W[:,None],np.diag(1/p)]); F=np.linalg.inv(A.T@A); xx=lin(v-mod(q2),sg,B,p)[0]
    print(f'{n}: chi2 {c2:.1f} P {q2[0]:.0f} K {q2[1]:.1f} e {np.hypot(q2[2],q2[3]):.2f}','' if k==0 else 'terms '+' '.join('%.2f+-%.2f'%(a,s) for a,s in zip(xx[-k:],np.sqrt(np.diag(F))[-k:]))); return c2
t0=t-57000; show('planet only',None); u=np.where(D.g=='C07',(t-t[D.g=='C07'].mean())/365.25,0.)[:,None]; show('C07 slope',u)
for c in('S','Ha6'):
    P,(a,b)=CUR[c]; z=(a*np.cos(TAU*t0/P)+b*np.sin(TAU*t0/P))[:,None]; show(f'{c} cycle curve, {P:.0f} d, one free size (m/s)',z); show('   the same + C07 slope',np.c_[z,u])
best=None
for P in np.linspace(1500,4500,31):
    X=np.c_[np.cos(TAU*t0/P),np.sin(TAU*t0/P)]; q2,c2=fit(v,sg,X); best=min(best or (1e9,),(c2,P,q2,np.hypot(*lin(v-mod(q2),sg,np.c_[B0,X],np.r_[p0,1e4,1e4])[0][-2:])),key=lambda z:z[0])
print('free second sinusoid 1,500-4,500 d: chi2 %.1f at %.0f d, %.1f m/s; planet'%(best[0],best[1],best[3]),best[2].round(2))
