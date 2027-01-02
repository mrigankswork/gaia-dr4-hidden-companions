"""likelihood-ratio test with refitted noise. usage lrt.py L|C seed nsim -> appends gains to lrt_<mode>_<seed>.txt"""
import sys,time; mode,seed,nsim=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); sys.argv=['x','none']; exec(open('t3822.py').read()); from scipy.linalg import cho_factor,cho_solve,solve_triangular
q=o if mode=='L' else b; t,v,s,B=setup(q); hm=q.ins.str.startswith('H').values; v=v-B@np.array([np.median(v[B[:,k]>0]) for k in range(B.shape[1])]); dt2=(t[:,None]-t[None])**2/2; dtp=np.pi*(t[:,None]-t[None]); BB=B@B.T*400.; n=len(t); lo,hi=(100,2500) if mode=='L' else (514,778); fr=np.arange(1/hi,1/lo,1/np.ptp(t)/5); P=1/fr; CC,SS=np.cos(TAU*(t[:,None]-57000)*fr),np.sin(TAU*(t[:,None]-57000)*fr)
LB=np.array([-3,-3,0,2,15,-2.]); UB=np.array([2.5,2.5,3.2,6.2,23,1.6])
def ch(z):
    if (z[:6]<LB).any() or (z[:6]>UB).any(): return None
    K=np.exp(2*z[2]-dt2/np.exp(2*z[3])-np.sin(dtp/z[4])**2/2/np.exp(2*z[5]))+BB; K[np.diag_indices(n)]+=s**2+np.exp(2*np.where(hm,z[0],z[1]))
    try: return np.linalg.cholesky(K)
    except Exception: return None
def nl0(z,y):
    L=ch(z); 
    if L is None: return 1e9
    r=solve_triangular(L,y,lower=True,check_finite=False); return .5*r@r+np.log(np.diag(L)).sum()
def nl1(z,y):
    L=ch(z); p=np.exp(z[6])
    if L is None or not lo*.97<p<hi*1.03: return 1e9
    a=TAU*(t-57000)/p; X=solve_triangular(L,np.c_[y,np.cos(a),np.sin(a)],lower=True,check_finite=False); r=X[:,0]; M=X[:,1:]; h=M.T@r; return .5*r@r-.5*h@np.linalg.solve(M.T@M,h)+np.log(np.diag(L)).sum()
def scan(L,y):
    w=lambda a: solve_triangular(L,a,lower=True,check_finite=False); c,d,r=w(CC),w(SS),w(y); a,b_,x=(c*c).sum(0),(d*d).sum(0),(c*d).sum(0); e,g=c.T@r,d.T@r; return .5*(e*e*b_-2*e*g*x+g*g*a)/(a*b_-x*x)
def gain(y,z0,deep=False):
    op=dict(maxiter=600 if deep else 170,adaptive=True,xatol=1e-3,fatol=1e-2); m0=minimize(nl0,z0,(y,),method='Nelder-Mead',options=op); g=scan(ch(m0.x),y); pk=[]
    for j in np.argsort(g)[::-1]:
        if all(abs(np.log(P[j]/p))>.07 for p in pk): pk.append(P[j])
        if len(pk)>(3 if deep else 1): break
    best=None
    for p in pk:
        m=minimize(nl1,np.r_[m0.x,np.log(p)],(y,),method='Nelder-Mead',options=dict(op,maxiter=1200 if deep else 230)); best=m if best is None or m.fun<best.fun else best
    return m0.fun-best.fun,np.exp(best.x[6]),m0.x,best.x
if __name__=='__main__':
    z0=np.array([-.5,0,1.95,3.45,18.7,-.68]); G,p,z,z1=gain(v,z0,True); print(mode,'real gain %.2f at %.1f d; noise without planet amp %.1f decay %.0f, with planet amp %.1f decay %.0f'%(G,p,np.exp(z[2]),np.exp(z[3]),np.exp(z1[2]),np.exp(z1[3])),flush=True); Lz=ch(z); K0=Lz@Lz.T-BB; U=np.linalg.cholesky(K0+1e-9*np.eye(n)); rng=np.random.default_rng(seed*100+(mode=='C')); t0=time.time(); f=open(f'lrt_{mode}_{seed}.txt','a')
    for i in range(nsim):
        y=U@rng.normal(size=n); g=gain(y,z); g=max(g,gain(y,z,True),key=lambda a:a[0]) if g[0]>13 else g; f.write('%.3f %.1f\n'%g[:2]); f.flush()
    print('done',nsim,round(time.time()-t0),'s')
