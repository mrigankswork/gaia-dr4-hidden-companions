"""lrt2.py key seed seconds lo hi: two-orbit likelihood-ratio test with refitted noise"""
import sys,time; key,seed,T,lo,hi=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]); sys.argv=['x',key]; src=open('gpper.py').read().split('z0s=[')[0]; src=src.replace('2<z[3]<60','8.9<z[3]<9.9'); exec(src)
fr=np.arange(1/hi,1/lo,1/np.ptp(t)/5); C=np.cos(TAU*(t[:,None]-57000)*fr); S=np.sin(TAU*(t[:,None]-57000)*fr)
def nl(z,y,k):
    L=ch(z[:5]); 
    if L is None: return 1e9
    p=np.exp(z[5:5+k]); 
    if ((p<lo*.98)|(p>hi*1.02)).any(): return 1e9
    X=solve_triangular(L,np.column_stack([y]+[g(TAU*(t-57000)/q) for q in p for g in(np.cos,np.sin)]),lower=True,check_finite=False); r,M=X[:,0],X[:,1:]; h=M.T@r
    try: return .5*r@r-(.5*h@np.linalg.solve(M.T@M,h) if k else 0)+np.log(np.diag(L)).sum()
    except np.linalg.LinAlgError: return 1e9
op=lambda k:dict(maxiter=k,adaptive=True,fatol=.01,xatol=1e-3)
def nxt(y,z,k,deep):
    L=ch(z[:5]); w=lambda a:solve_triangular(L,a,lower=True,check_finite=False); p=np.exp(z[5:]); pr=lambda a:a
    if k: Q=np.linalg.qr(w(np.column_stack([g(TAU*(t-57000)/q) for q in p for g in(np.cos,np.sin)])))[0]; pr=lambda a:a-Q@(Q.T@a)
    c,d,r=pr(w(C)),pr(w(S)),pr(w(y)); a_,b_,x=(c*c).sum(0),(d*d).sum(0),(c*d).sum(0); e,g=c.T@r,d.T@r; G=.5*(e*e*b_-2*e*g*x+g*g*a_)/np.maximum(a_*b_-x*x,1e-9); u=[]
    for j in np.argsort(G)[::-1]:
        if all(abs(np.log(fr[j]/h))>.03 for h in u) and all(abs(np.log(fr[j]*q))>.02 for q in p): u.append(fr[j])
        if len(u)>(3 if deep else 1): break
    return min((minimize(nl,np.r_[z,-np.log(q)],(y,k+1),method='Nelder-Mead',options=op(1000 if deep else 240)) for q in u),key=lambda m:m.fun)
def gain(y,zs,deep=False):
    m0=min((minimize(nl,z,(y,0),method='Nelder-Mead',options=op(700 if deep else 180)) for z in (zs if deep else zs[:1])),key=lambda m:m.fun); m1=nxt(y,m0.x,0,deep); m2=nxt(y,m1.x,1,deep); return m0.fun-m1.fun,m0.fun-m2.fun,np.exp(m2.x[5]),np.exp(m2.x[6]),m0.x
z0s=[np.array([0.5,np.log(v.std()),np.log(20),p,-.6]) for p in (9.1,9.4,9.7)]; G=gain(v,z0s,True); z=G[4]; g=gain(v,[z]); print(key,'real: one orbit %.1f, two orbits %.1f at %.2f and %.2f; shallow %.1f %.1f'%(*G[:4],*g[:2]),flush=True)
L0=ch(z); U=np.linalg.cholesky(L0@L0.T-BB+1e-6*np.eye(n)); rng=np.random.default_rng(seed); t0=time.time(); f=open(f'l2K_{key}_{seed}.txt','a'); i=0
while time.time()-t0<T:
    y=U@rng.normal(size=n); g=gain(y,[z]); g=max(g,gain(y,[z]+z0s[1:4],True),key=lambda a:a[1]) if g[1]>G[1]*.75 else g; f.write('%.3f %.3f %.2f %.2f\n'%g[:4]); f.flush(); i+=1
print('done',i)
