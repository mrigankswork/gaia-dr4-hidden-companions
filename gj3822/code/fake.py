"""can this star's own rotation noise fake the 632-day signal? 1000 made-up speed sets with the fitted noise and no planet, same nights"""
import sys,json; sys.argv=['x','none']; exec(open('t3822.py').read()); from scipy.optimize import minimize
t,v,s,B=setup(o); hh=o.ins.str.startswith('H').values; r=hs.lin(B,v,s)[1]; sg=np.hypot(s,6.); fr=np.arange(1/2500,1/100,1/5608/6); P=1/fr
def sc(u,m=None):
    m=np.ones(len(t),bool) if m is None else m; D=B[m]; D=D[:,D.sum(0)>0]; sig=hs.jit(hs.lin(D,u[m],s[m])[1],s[m],D.shape[1]); z,c=hs.pg(t[m],D,u[m],sig,P); return m.sum()/2*np.log(c/(c-z))
g=sc(v); gH,gN=sc(v,hh),sc(v,~hh); print('real: together %.1f at %.0f d; HARPS %.1f at %.0f d; HARPS-N %.1f at %.0f d'%(g.max(),P[g.argmax()],gH.max(),P[gH.argmax()],gN.max(),P[gN.argmax()]))
rng=np.random.default_rng(5); dt=t[:,None]-t[None]; out=[]
for (a,l,p,w) in ((7.0,32,18.7,.5),(6.7,95,18.6,.5),(7.0,60,18.7,1.0)):
    K=a*a*np.exp(-dt**2/2/l**2-np.sin(np.pi*dt/p)**2/2/w**2)+np.diag(s**2+1.); Lc=np.linalg.cholesky(K); M=[];bo=0
    for _ in range(400):
        u=Lc@rng.normal(size=len(t)); q=sc(u); M.append(q.max()); qH,qN=sc(u,hh),sc(u,~hh); bo+=(qH.max()>=.7*gH.max())and(qN.max()>=.7*gN.max())and abs(np.log(P[qH.argmax()]/P[qN.argmax()]))<.06
    M=np.array(M); print('noise amp %.1f decay %d: best score of 400 made-up sets: max %.1f, 99%% %.1f, median %.1f; reach the real score: %d; both telescopes strong at one period: %d'%(a,l,M.max(),np.percentile(M,99),np.median(M),(M>=g.max()).sum(),bo))
D=pd.read_pickle('col3822.pkl'); tt=D.bjd.values-2400000; mk=D['mask'].values; BB=np.c_[(mk=='M2')&(tt<56740),(mk=='M2')&(tt>=56740),mk=='K5'].astype(float); BB=BB[:,BB.sum(0)>0]; B1=np.ones((len(tt),1))
for c in('sidx','ha'):
    u=D[c].values; lo=np.median(u); sd=1.4826*np.median(abs(u-lo)); ok=(abs(u-lo)<5*sd)&(D.sn.values>20); f2=np.arange(1/6000,1/200,1/3797/8)
    z,cc=hs.pg(tt[ok],B1[ok],(u[ok]-lo)/sd,np.ones(ok.sum()),1/f2); g=ok.sum()/2*np.log(cc/(cc-z)); pk=[]
    for j in np.argsort(g)[::-1]:
        if all(abs(np.log(f2[j]*p))>.08 for p,_ in pk): pk.append((float(round(1/f2[j])),float(round(g[j],1))))
        if len(pk)>5: break
    i=g.argmax(); A=np.c_[np.cos(TAU*tt*f2[i]),np.sin(TAU*tt*f2[i]),B1]; q,rr=hs.lin(A[ok],((u-lo)/sd)[ok],np.ones(ok.sum())); z,cc=hs.pg(tt[ok],A[ok],rr/rr.std(),np.ones(ok.sum()),1/f2); g2=ok.sum()/2*np.log(cc/(cc-z)); nr=abs(np.log(1/f2/632))<.06; print(c,'long periods',pk,'| after removing the strongest: best %.0f d %.1f, near 632 d %.1f'%(1/f2[g2.argmax()],g2.max(),g2[nr].max()))
