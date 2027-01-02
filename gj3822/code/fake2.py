import sys,time; seed,T=int(sys.argv[1]),float(sys.argv[2]); sys.argv=['x','none']; exec(open('t3822.py').read()); from scipy.linalg import cho_factor,cho_solve,solve_triangular
t,v,s,B=setup(o); hm=o.ins.str.startswith('H').values; v=v-B@np.array([np.median(v[B[:,k]>0]) for k in range(B.shape[1])]); dt=t[:,None]-t[None]; BB=B@B.T*400.
def cov(z,bb=True):
    K=np.exp(2*z[2])*np.exp(-dt**2/2/np.exp(2*z[3])-np.sin(np.pi*dt/z[4])**2/2/np.exp(2*z[5])); K[np.diag_indices(len(t))]+=s**2+np.exp(2*np.where(hm,z[0],z[1])); return K+BB if bb else K
def lp(z):
    if not(-3<z[0]<2.5 and -3<z[1]<2.5 and 0<z[2]<3.2 and 2<z[3]<6.2 and 15<z[4]<23 and -2<z[5]<1.6): return -1e18
    try: c=cho_factor(cov(z),lower=True,overwrite_a=True,check_finite=False)
    except Exception: return -1e18
    return -.5*v@cho_solve(c,v,check_finite=False)-np.log(np.diag(c[0])).sum()
rng=np.random.default_rng(seed); W=np.c_[rng.normal(-.5,.5,20),rng.normal(0,.5,20),rng.normal(1.9,.15,20),rng.normal(3.6,.4,20),rng.normal(18.7,.4,20),rng.normal(-.5,.4,20)]; L=np.array([lp(w) for w in W]); C=[]; t0=time.time(); n=0
while time.time()-t0<T*.4:
    for h in(0,1):
        I=np.arange(h,20,2); Q=rng.choice(np.arange(1-h,20,2),len(I)); z=(1+rng.uniform(size=len(I)))**2/2; Y=W[Q]+z[:,None]*(W[I]-W[Q]); l=np.array([lp(y) for y in Y]); ok=np.log(rng.uniform(size=len(I)))<5*np.log(z)+l-L[I]; W[I[ok]]=Y[ok]; L[I[ok]]=l[ok]
    n+=1; C.append(np.c_[W,L])
C=np.concatenate(C[n//3:]); q=np.percentile(C,[5,50,95],0); print('no-planet noise: amp %.1f (%.1f-%.1f) decay %.0f (%.0f-%.0f) d rot %.1f shape %.2f (%.2f-%.2f), draws %d'%(*np.exp(q[[1,0,2],2]),*np.exp(q[[1,0,2],3]),q[1,4],*np.exp(q[[1,0,2],5]),len(C)))
fr=np.arange(1/2500,1/100,1/5608/5); P=1/fr; CS=np.array([np.cos(TAU*(t[:,None]-57000)*fr),np.sin(TAU*(t[:,None]-57000)*fr)])
def scan(Lc,Y,m):
    # correlated-noise weighted gain for every period; Y columns = data sets
    w=lambda a: solve_triangular(Lc,a,lower=True,check_finite=False); c,d,y=w(CS[0][m]),w(CS[1][m]),w(Y[m]); a,b,x=(c*c).sum(0),(d*d).sum(0),(c*d).sum(0); e,g=c.T@y,d.T@y; return .5*(e*e*b[:,None]-2*e*g*x[:,None]+g*g*a[:,None])/(a*b-x*x)[:,None]
al=np.ones(len(t),bool); rt=[];hit=0;both=0;tot=0;mx=0;RR=[]
while time.time()-t0<T:
    z=C[rng.integers(len(C)),:6]; K0=cov(z,False); K=K0+BB; U=np.linalg.cholesky(K0)@rng.normal(size=(len(t),40)); Y=np.c_[v,U]; g=scan(np.linalg.cholesky(K),Y,al); gH=scan(np.linalg.cholesky(K[np.ix_(hm,hm)]),Y,hm); gN=scan(np.linalg.cholesky(K[np.ix_(~hm,~hm)]),Y,~hm); M,MH,MN=g.max(0),gH.max(0),gN.max(0); pH,pN=P[gH.argmax(0)],P[gN.argmax(0)]; RR.append((M[0],MH[0],MN[0],P[g[:,0].argmax()],pH[0],pN[0])); hit+=(M[1:]>=M[0]).sum(); both+=((MH[1:]>=.5*MH[0])&(MN[1:]>=.5*MN[0])&(abs(np.log(pH[1:]/pN[1:]))<.06)).sum(); tot+=40; mx=max(mx,M[1:].max())
RR=np.median(RR,0); print('real score %.1f (HARPS %.1f, HARPS-N %.1f) at %.0f d (%.0f, %.0f); made-up sets %d: best %.1f, reach real score %d, both telescopes at one period %d'%(*RR,tot,mx,hit,both))
