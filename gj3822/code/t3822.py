import numpy as np,pandas as pd,hs,sys; from scipy.optimize import least_squares,minimize; TAU=2*np.pi
part=sys.argv[1]; R=pd.read_pickle('deep_s210.582+13.690.pkl'); o=hs.load('s210.582+13.690',R); H=o.ins.str.startswith('H').values; a,b=o[H].reset_index(drop=True),o[~H].reset_index(drop=True)
def setup(q): return q.t.values,q.v.values,np.hypot(q.s.values,.5),np.array([(q.ins==g).values*1. for g in sorted(q.ins.unique())]).T
def ll(th,q,free=True):
    # th: lnP,sqrt(e)cosw,sqrt(e)sinw,phase(tp frac),K,lnjit ; offsets profiled
    t,v,s,B=q; 
    if th[1]**2+th[2]**2>.9 or abs(th[3])>3 or not -3<th[5]<3.5 or not 0<=th[4]<100: return -1e18
    X=hs.kepl(t,*th[:4])[:,0]*th[4]; sg=np.sqrt(s**2+np.exp(2*th[5])); c,r=hs.lin(B,v-X,sg); return -.5*((r/sg)**2).sum()-np.log(sg).sum()
def flat(q):
    f=lambda j:-ll([6,0,0,0,0,j[0]],q); m=minimize(f,[1.5],method='Nelder-Mead'); return -m.fun
def best(q,P0=(560,700),n=60,seed=0):
    rng=np.random.default_rng(seed); B=None
    for _ in range(n):
        x0=[np.log(rng.uniform(*P0)),*rng.normal(0,.35,2),rng.uniform(),rng.uniform(4,12),1.5]; m=minimize(lambda z:-ll(z,q),x0,method='Nelder-Mead',options=dict(maxiter=2500,xatol=1e-4,fatol=1e-3)); 
        if B is None or m.fun<B.fun: B=m
    return B
def mcmc(q,x,n=5000,nw=30,seed=1,lim=(400,1000)):
    rng=np.random.default_rng(seed); pr=lambda z: ll(z,q) if np.log(lim[0])<z[0]<np.log(lim[1]) else -1e18
    W=x+rng.normal(size=(nw,6))*[.004,.05,.05,.01,.3,.05]; L=np.array([pr(w) for w in W]); C=[]
    for i in range(n//nw*6):
        for h in(0,1):
            I=np.arange(h,nw,2); J=rng.choice(np.arange(1-h,nw,2),len(I)); z=(1+rng.uniform(size=len(I)))**2/2; Y=W[J]+z[:,None]*(W[I]-W[J]); l=np.array([pr(y) for y in Y]); ok=np.log(rng.uniform(size=len(I)))<5*np.log(z)+l-L[I]; W[I[ok]]=Y[ok]; L[I[ok]]=l[ok]
        if i>n//nw*2: C.append(np.c_[W,L])
    return np.concatenate(C)
def show(C,Ms=.58):
    P=np.exp(C[:,0]); e=np.minimum(C[:,1]**2+C[:,2]**2,.95); K=C[:,4]; m=K*np.sqrt(1-e**2)/28.4329*Ms**(2/3)*(P/365.25)**(1/3)*317.83; 
    for n,z in(('P',P),('e',e),('K',K),('msini Earth',m),('jit',np.exp(C[:,5]))): print('  ',n,'%.3f  (%.3f %.3f)'%tuple(np.percentile(z,[50,16,84])),end=' ')
    print()
if part=='A' or part=='Ar':
    tr,te=(a,b) if part=='A' else (b,a); q,p=setup(tr),setup(te); m=best(q); print(part,'train',len(tr),'gain',round(-m.fun-flat(q),1),np.r_[np.exp(m.x[0]),m.x[1:]].round(2)); C=mcmc(q,m.x); show(C); f0=flat(p); rng=np.random.default_rng(2); S=C[rng.choice(len(C),400)]; G=[];Rf=[]
    ng=0
    for s in S:
        X=hs.kepl(p[0],*s[:4])[:,0]*s[4]; g=minimize(lambda j:-ll([*s[:5],j[0]],p),[1.5],method='Nelder-Mead'); G.append(-g.fun-f0); sg=np.hypot(p[2],np.exp(g.x[0])); A=np.c_[X,p[3]]/sg[:,None]; N=np.linalg.pinv(A.T@A) if np.isfinite(A).all() else np.full((A.shape[1],)*2,np.nan); Rf.append(((N@A.T@(p[1]/sg))[0],N[0,0]**.5))
    G=np.array(G); Rf=np.array(Rf); j=G.argmax(); w=np.exp(G-G.max()); print('  prediction gain over flat: best %.1f median %.1f, share of draws better than flat %.2f, mean-likelihood gain %.1f'%(G.max(),np.median(G),(G>0).mean(),np.log(np.exp(G-G.max()).mean())+G.max())); print('  amplitude factor at the best draw %.2f +- %.2f; weighted %.2f'%(*Rf[j],(w*Rf[:,0]).sum()/w.sum())); print('  best draw P %.1f e %.2f K %.2f'%(np.exp(S[j][0]),S[j][1]**2+S[j][2]**2,S[j][4]))
if part=='J':
    q=setup(o); m=best(q); print('joint gain',round(-m.fun-flat(q),1)); C=mcmc(q,m.x,n=9000); show(C); np.save('mc3822.npy',C)
    for nm,msk in(('HARPS',H),('HARPS-N 1st half',~H&(o.t.values<np.median(b.t))),('HARPS-N 2nd half',~H&(o.t.values>=np.median(b.t)))):
        z=o[msk]; t,v,s,B=setup(z); x=m.x; sg=np.hypot(s,np.exp(x[5])); A=np.c_[hs.kepl(t,*x[:4])[:,0]*x[4],B]/sg[:,None]; N=np.linalg.inv(A.T@A); print('  ',nm,len(z),'factor %.2f +- %.2f'%((N@A.T@(v/sg))[0],N[0,0]**.5))
    # activity in model
    t,v,s,B=setup(o); sg=np.hypot(s,np.exp(m.x[5])); X=hs.kepl(t,*m.x[:4])[:,0]*m.x[4]
    for c in hs.C:
        u=o[c].values.astype(float); g=pd.Series(u).groupby(o.ins.values); u=(u-g.transform('median'))/np.maximum(g.transform('std'),1e-9); u=np.nan_to_num(u.values); A=np.c_[X,u,B]/sg[:,None]; N=np.linalg.inv(A.T@A); k=N@A.T@(v/sg); print('   with',c,'factor %.2f +- %.2f, slope %.2f +- %.2f'%(k[0],N[0,0]**.5,k[1],N[1,1]**.5),'r with orbit %.2f'%np.corrcoef(u,X)[0,1])
if part=='B':
    t,v,s,B=setup(b); r=hs.lin(B,v,s)[1]; sg=hs.jit(r,s,B.shape[1]); fr=np.arange(1/5000,1/10,1/3797/5); P=1/fr; z,c=hs.pg(t,B,v,sg,P); G=len(t)/2*np.log(c/(c-z)); near=abs(np.log(P/639))<.06; print('HARPS-N alone: best',round(P[G.argmax()],1),round(G.max(),1),'near 639:',round(G[near].max(),1)); rng=np.random.default_rng(0); M=[];Mn=[]
    for _ in range(300):
        u=r.copy()
        for g in range(B.shape[1]): j=np.where(B[:,g]>0)[0]; u[j]=r[rng.permutation(j)]
        z,c=hs.pg(t,B,u,sg,P); g=len(t)/2*np.log(c/(c-z)); M.append(g.max()); Mn.append(g[near].max())
    print('  shuffles: any period max %.1f, near 639 max %.1f'%(max(M),max(Mn)))
    for c in hs.C:
        for nm,q in(('HARPS-N',b),('HARPS',a)):
            u=q[c].values.astype(float); 
            if not np.isfinite(u).sum()>30: continue
            u=np.where(np.isfinite(u),u,np.nanmedian(u)); tt,_,_,BB=setup(q); BB=np.c_[BB,(tt-tt.mean())/1000,(tt>56740)*1.] if nm=='HARPS-N' else np.c_[BB,(tt-tt.mean())/1000]; ru=hs.lin(BB,u,np.ones(len(u)))[1]; sd=ru.std(); f2=np.arange(1/(1.3*np.ptp(tt)),1/10,1/np.ptp(tt)/5); z,cc=hs.pg(tt,BB,u/sd,np.ones(len(u)),1/f2); g=len(u)/2*np.log(cc/(cc-z)); nr=abs(np.log(1/f2/632))<.06; print('  ',nm,c,'best %.1f d %.1f; near 632 d %.1f'%(1/f2[g.argmax()],g.max(),g[nr].max()))
