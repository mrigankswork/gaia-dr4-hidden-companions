"""lrtg.py key seed nsim lo hi : likelihood-ratio test with refitted quasi-periodic noise for one star"""
import sys,time; key,seed,nsim,lo,hi=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]); src=open('gpper.py').read().split('z0s=[')[0]; src=src.replace('2<z[3]<60','8.4<z[3]<9.4'); exec(src)
fr=np.arange(1/hi,1/lo,1/np.ptp(t)/5); C=np.cos(TAU*(t[:,None]-57000)*fr); S=np.sin(TAU*(t[:,None]-57000)*fr)
def nl(z,y,P):
    L=ch(z[:5]); 
    if L is None: return 1e9
    if P: p=np.exp(z[5]); A=np.c_[y,np.cos(TAU*(t-57000)/p),np.sin(TAU*(t-57000)/p)]
    else: A=y[:,None]
    if P and not lo*.98<p<hi*1.02: return 1e9
    X=solve_triangular(L,A,lower=True,check_finite=False); r,M=X[:,0],X[:,1:]; h=M.T@r; return .5*r@r-(.5*h@np.linalg.solve(M.T@M,h) if P else 0)+np.log(np.diag(L)).sum()
op=lambda k:dict(maxiter=k,adaptive=True,fatol=.01,xatol=1e-3)
def gain(y,z0,deep=False):
    zs=z0 if deep else z0[:1]; m0=min((minimize(nl,z,(y,0),method='Nelder-Mead',options=op(700 if deep else 180)) for z in zs),key=lambda m:m.fun); L=ch(m0.x); w=lambda a:solve_triangular(L,a,lower=True,check_finite=False); c,d,r=w(C),w(S),w(y); a_,b_,x=(c*c).sum(0),(d*d).sum(0),(c*d).sum(0); e,g=c.T@r,d.T@r; G=.5*(e*e*b_-2*e*g*x+g*g*a_)/(a_*b_-x*x); u=[]
    for k in np.argsort(G)[::-1]:
        if all(abs(np.log(fr[k]/h))>.03 for h in u): u.append(fr[k])
        if len(u)>(3 if deep else 1): break
    b=min((minimize(nl,np.r_[m0.x,-np.log(q)],(y,1),method='Nelder-Mead',options=op(900 if deep else 220)) for q in u),key=lambda m:m.fun); return m0.fun-b.fun,np.exp(b.x[5]),m0.x,b.x
z0s=[np.array([0.5,np.log(v.std()),np.log(20),p,-.6]) for p in (8.6,8.9,9.2)]; G,p,z,z1=gain(v,z0s,True); print(key,'real gain %.2f at %.2f; shallow %.2f; noise amp %.1f decay %.0f rot %.2f -> %.1f %.0f %.2f'%(G,p,gain(v,[z])[0],np.exp(z[1]),np.exp(z[2]),z[3],np.exp(z1[1]),np.exp(z1[2]),z1[3]),flush=True)
L0=ch(z); U=np.linalg.cholesky(L0@L0.T-BB+1e-6*np.eye(n)); rng=np.random.default_rng(seed); t0=time.time(); f=open(f'lgK_{key}_{seed}.txt','a')
for i in range(nsim):
    y=U@rng.normal(size=n); g=gain(y,[z]); g=max(g,gain(y,[z]+z0s[1:4],True),key=lambda a:a[0]) if g[0]>G*.7 else g; f.write('%.3f %.2f\n'%g[:2]); f.flush()
    if time.time()-t0>float(sys.argv[6]): break
print('done',i+1,round(time.time()-t0))
