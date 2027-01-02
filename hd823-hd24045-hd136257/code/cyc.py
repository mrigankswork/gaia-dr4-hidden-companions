"""calcium and H-alpha indices of HD 823 against the planet's speed curve (CYCLE-TEST.md)"""
import glob,numpy as np,pandas as pd,sys; exec(open('resid823.py').read().split("fr=np.arange(")[0]); from scipy.stats import spearmanr
C=299792.458; L=[]
for f in sorted(glob.glob('s1d/HD823_*.npz')):
    z=np.load(f); o=dict(mjd=float(z['mjd']),bjd=float(z['bjd'])-2400000,snr=float(z['snr']),s1=float(z['s1'])); b=1+16.46/C
    def band(k,c,w,tri=False):
        x=z[k+'w']/b; F=z[k+'f']; E=np.abs(z[k+'e']) if k+'e' in z.files else np.sqrt(np.abs(F)); dx=np.gradient(x); q=np.clip(1-abs(x-c)/w,0,None) if tri else (abs(x-c)<w/2)*1.; q=q*dx; return (q*F).sum()/q.sum(),np.sqrt(((q*E)**2).sum())/q.sum()
    H,eH=band('ca',3968.470,1.09,True); K,eK=band('ca',3933.664,1.09,True); V,eV=band('ca',3901.07,20); R,eR=band('ca',4001.07,20); a,ea=band('ha',6562.808,1.6); a6,ea6=band('ha',6562.808,.6); l,_=band('ha',6550.87,10.75); r_,_=band('ha',6580.31,8.75)
    o.update(S=(H+K)/(V+R),eS=np.hypot(eH,eK)/(V+R),VR=V/R,Ha=2*a/(l+r_),eHa=2*ea/(l+r_),Ha6=2*a6/(l+r_),H=H/R,K=K/V); L.append(o)
A=pd.DataFrame(L); A['night']=np.floor(A.bjd-.2); print('spectra',len(A)); 
N=A.groupby('night').apply(lambda g:pd.Series(dict(t=g.bjd.mean(),n=len(g),**{c:np.average(g[c],weights=1/g.eS**2) for c in('S','VR','H','K')},Ha=np.average(g.Ha,weights=1/g.eHa**2),Ha6=np.average(g.Ha6,weights=1/g.eHa**2),eS=(1/g.eS**2).sum()**-.5,eHa=(1/g.eHa**2).sum()**-.5)),include_groups=False).reset_index()
D['night']=np.floor(D.t-.2); D['pl']=mod(q); D['res']=v-mod(q)-B0@x; M=D[D.g!='H'].merge(N,on='night',suffixes=('','_s')); print('matched nights',len(M)); M.to_csv('activity823.csv',index=False)
M['yr']=((M.t-51544.5)/365.25+2000).astype(int); print(M.groupby(['g','yr'])[['S','Ha','Ha6','VR','pl','res']].median().round(4).T.to_string()); print(M.groupby('g')[['S','eS','Ha','eHa','VR']].median().round(5).to_string())
gg=sorted(M.g.unique()); ZZ=np.array([(M.g==a)*1. for a in gg]).T
for c in('S','Ha','Ha6'):
    y=M[c].values.copy(); ok=np.ones(len(y),bool)
    for _ in range(3): bb=np.linalg.lstsq(ZZ[ok],y[ok],rcond=None)[0]; r0=y-ZZ@bb; ok=abs(r0)<4*1.4826*np.median(abs(r0[ok]))
    X=np.c_[ZZ,M['pl'].values/28.]; sd={a:1.4826*np.median(abs(r0[ok&(M.g==a)]-np.median(r0[ok&(M.g==a)]))) for a in gg}; w=1/M.g.map(sd).values
    def ls(X): F=np.linalg.inv((X[ok]*w[ok,None]).T@(X[ok]*w[ok,None])); b=F@((X[ok]*w[ok,None]).T@(y[ok]*w[ok])); return b,np.sqrt(np.diag(F))
    b,e=ls(X); m0=np.average(y[ok]); print(f'{c}: nights {ok.sum()}, change per 28 m/s of planet speed {b[-1]/m0*100:+.2f} +- {e[-1]/m0*100:.2f} % ({b[-1]/e[-1]:+.1f} errors)','by era',{a:'%.2f'%spearmanr(M.pl[ok&(M.g==a)],y[ok&(M.g==a)])[0] for a in gg},'with residual speeds',{a:'%.2f'%spearmanr(M.res[ok&(M.g==a)],y[ok&(M.g==a)])[0] for a in gg})
    t2=TAU*(M.t.values-57000)/5350; b,e=ls(np.c_[ZZ,np.cos(t2),np.sin(t2)]); print('    swing at 5,350 d: %.2f +- %.2f %%'%(np.hypot(*b[-2:])/m0*100,np.hypot(*e[-2:])/2**.5/m0*100))
# speeds with activity terms (slope per era)
k=D.merge(N[['night','S','Ha']],on='night',how='left'); E=[]; 
for a in gg:
    for c in('S','Ha'):
        m=(k.g==a).values&np.isfinite(k[c].values); u=np.zeros(len(k)); z=k[c].values[m]; md=np.median(z); s=1.4826*np.median(abs(z-md)); u[m]=np.clip((z-md)/s,-4,4); E.append(u)
E=np.array(E).T
for nm,ex in(('no activity terms',None),('calcium + H-alpha, slope per era',E),('calcium only',E[:,::2]),('H-alpha only',E[:,1::2])):
    q2,c2=fit(v,sg,ex); print(f'{nm}: chi2 {c2:.1f}, P {q2[0]:.0f}, K {q2[1]:.1f}, e {np.hypot(q2[2],q2[3]):.2f}')
