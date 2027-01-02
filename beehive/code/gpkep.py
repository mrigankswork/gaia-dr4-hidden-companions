"""gpkep.py key seed seconds rotlo rothi P1[,P2] out : orbits with free shape + quasi-periodic star noise (ensemble MCMC)"""
import sys,time; key,seed,T,rl,rh,Ps,out=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),[float(x) for x in sys.argv[6].split(',')],sys.argv[7]; sys.argv=['x',key]; src=open('gpper.py').read().split('z0s=[')[0]; exec(src); N=len(Ps)
def lp(z):
    X=0; 
    for j in range(N):
        a=z[5*j:5*j+5]; e=a[1]**2+a[2]**2
        if e>.9 or not 0<=a[4]<200 or abs(a[3])>1.5 or abs(a[0]-np.log(Ps[j]))>.15: return -1e18
        X=X+hs.kepl(t,*a[:4])[:,0]*a[4]
        X=X; 
    q=z[5*N:]
    if not rl<q[3]<rh: return -1e18
    L=ch(q)
    if L is None: return -1e18
    r=solve_triangular(L,v-X,lower=True,check_finite=False); pe=sum(np.log(max(1-(z[5*j+1]**2+z[5*j+2]**2),1e-3))*2 for j in range(N)); return -.5*r@r-np.log(np.diag(L)).sum()+pe
rng=np.random.default_rng(seed); D_=5*N+5; best=None
def start():
    z=[]
    for p in Ps: z+=[np.log(p)+rng.normal(0,.003),rng.normal(0,.15),rng.normal(0,.15),rng.uniform(0,1),rng.uniform(15,45)]
    return np.array(z+[.5,np.log(15),3.,(rl+rh)/2,-.6])
for _ in range(14):
    m=minimize(lambda z:-lp(z),start(),method='Nelder-Mead',options=dict(maxiter=2500,adaptive=True,fatol=.01)); best=m if best is None or m.fun<best.fun else best
nw=4*D_//2*2; W=best.x+rng.normal(size=(nw,D_))*np.r_[[.002,.05,.05,.01,1.]*N,.2,.1,.15,.1,.1]; L_=np.array([lp(w) for w in W]); bad=L_<-1e17; W[bad]=best.x+rng.normal(size=(bad.sum(),D_))*1e-3; L_=np.array([lp(w) for w in W]); C=[]; t0=time.time(); n_=0
while time.time()-t0<T:
    for h in(0,1):
        I=np.arange(h,nw,2); J=rng.choice(np.arange(1-h,nw,2),len(I)); z=(1+rng.uniform(size=len(I)))**2/2; Y=W[J]+z[:,None]*(W[I]-W[J]); l=np.array([lp(y) for y in Y]); ok=np.log(rng.uniform(size=len(I)))<(D_-1)*np.log(z)+l-L_[I]; W[I[ok]]=Y[ok]; L_[I[ok]]=l[ok]
    n_+=1; C.append(np.c_[W,L_])
C=np.concatenate(C[n_//3:]); np.save(out,C[::3]); print(key,'steps',n_,'best',-best.fun)
for j in range(N):
    a=C[:,5*j:5*j+5]; P=np.exp(a[:,0]); e=a[:,1]**2+a[:,2]**2; K=a[:,4]
    for nm,x in(('P',P),('e',e),('K',K)): print('  orbit',j+1,nm,'%.3f (%.3f %.3f) 95%%<%.3f'%(*np.percentile(x,[50,16,84]),np.percentile(x,95)))
print('  noise amp %.1f decay %.0f rot %.2f jit %.1f'%(np.exp(np.median(C[:,5*N+1])),np.exp(np.median(C[:,5*N+2])),np.median(C[:,5*N+3]),np.exp(np.median(C[:,5*N]))))
