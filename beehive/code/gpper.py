"""gpper.py key Prot_guess: periodogram with quasi-periodic noise refitted. prints top peaks"""
import sys,hs; import numpy as np,pandas as pd; from scipy.linalg import solve_triangular; from scipy.optimize import minimize; TAU=2*np.pi
key=sys.argv[1]; R=pd.read_pickle('speeds.pkl'); o=hs.load(key,R); t,v,s=o.t.values,o.v.values,np.hypot(o.s.values,.5); B=np.array([(o.ins==g).values*1. for g in sorted(o.ins.unique())]).T; v=v-B@np.array([np.median(v[B[:,k]>0]) for k in range(B.shape[1])]); n=len(t); D=t[:,None]-t[None]; BB=B@B.T*(v.std()*30)**2; fr=np.arange(1/max(np.ptp(t)*1.3,100),1/1.1,1/np.ptp(t)/5); C=np.cos(TAU*(t[:,None]-57000)*fr); S=np.sin(TAU*(t[:,None]-57000)*fr)
def ch(z):
    if not(-3<z[0]<4.5 and -1<z[1]<5.5 and 1.5<z[2]<6 and 2<z[3]<60 and -2<z[4]<1.6): return None
    K=np.exp(2*z[1]-D**2/2/np.exp(2*z[2])-np.sin(np.pi*D/z[3])**2/2/np.exp(2*z[4]))+BB; K[np.diag_indices(n)]+=s**2+np.exp(2*z[0])
    try: return np.linalg.cholesky(K)
    except Exception: return None
def f(z,ps=()):
    L=ch(z); 
    if L is None: return 1e9
    A=np.array([g(TAU*(t-57000)/p) for p in ps for g in(np.cos,np.sin)]).reshape(-1,n).T; X=solve_triangular(L,np.c_[v,A],lower=True); r,M=X[:,0],X[:,1:]; h=M.T@r; return .5*r@r-(.5*h@np.linalg.solve(M.T@M,h) if len(ps) else 0)+np.log(np.diag(L)).sum()
def fit(ps,z0s): return min((minimize(f,z0,(ps,),method='Nelder-Mead',options=dict(maxiter=500,adaptive=True,fatol=.01)) for z0 in z0s),key=lambda m:m.fun)
z0s=[np.array([0.5,np.log(v.std()),np.log(20),p,-.6]) for p in (4,7,10,14,20,30)]; m=fit((),z0s); print(key,n,'noise only: jit %.1f amp %.1f decay %.0f rot %.2f w %.2f'%(*np.exp(m.x[:3]),m.x[3],np.exp(m.x[4]))); ps=()
for it in range(2):
    L=ch(m.x); w=lambda a:solve_triangular(L,a,lower=True); X0=w(np.array([g(TAU*(t-57000)/p) for p in ps for g in(np.cos,np.sin)]).reshape(-1,n).T) if ps else np.zeros((n,0)); Q=np.linalg.qr(X0)[0]; pr=lambda a:a-Q@(Q.T@a); c,d,r=pr(w(C)),pr(w(S)),pr(w(v)); a_,b_,x=(c*c).sum(0),(d*d).sum(0),(c*d).sum(0); e,g=c.T@r,d.T@r; G=.5*(e*e*b_-2*e*g*x+g*g*a_)/(a_*b_-x*x); u=[]
    for k in np.argsort(G)[::-1]:
        if all(abs(np.log(fr[k]/h))>.03 for h in u): u.append(fr[k])
        if len(u)>3: break
    res=[]
    for q in u: mm=fit(ps+(1/q,),[m.x]+z0s[1:3]); res.append((m.fun-mm.fun,1/q,mm))
    res.sort(key=lambda a:-a[0]); print('  step',it+1,' '.join('P %.3f refit gain %.1f;'%(a[1],a[0]) for a in res)); ps+=(res[0][1],); m=res[0][2]; print('     noise now: jit %.1f amp %.1f decay %.0f rot %.2f'%(*np.exp(m.x[:3]),m.x[3]))
