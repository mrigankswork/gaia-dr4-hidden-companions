# How many nights between 1 Feb and 31 May 2027 show both orbits of JS 196 again, with the two periods held and the timing free?
import numpy as np,sys; from astropy.time import Time
from scipy.linalg import solve_triangular as st
n=int(sys.argv[1]); rng=np.random.default_rng(n); src=open('../astra/beehive/fitrv.py').read(); exec(src[src.index('def model'):src.index('def getfit')]); Z=np.concatenate([np.load('../astra/beehive/'+f) for f in ('fcallgp.npy','fcowngp.npy')])
Z=np.c_[np.zeros(len(Z)),Z] if Z.shape[1]==10 else Z; Z[:,0]=0; a=Time('2027-02-01').mjd; TAU=2*np.pi
def K(t,A,P,le,lp,s): D=t[:,None]-t; return A*A*np.exp(-D**2/2/le**2-2*np.sin(np.pi*D/P)**2/lp**2)+np.eye(len(t))*(s*s+4**2)
grid=[(A,P,le,lp,s) for A in (6,12,20,30,45) for P in (9.1,9.5,9.9) for le in (10,25,60) for lp in (.6,1.4) for s in (2,8)]
def score(t,y):
    X1=np.ones((len(t),1)); X2=np.column_stack([X1]+[g(TAU*t/p) for p in (42.0,113.8) for g in (np.cos,np.sin)]); best=[-1e9,-1e9]
    for g in grid:
        L=np.linalg.cholesky(K(t,*g)); ld=np.log(np.diag(L)).sum(); W=st(L,np.column_stack([y,X2]),lower=True)
        for i,c in ((0,1),(1,5)):
            Q=np.linalg.qr(W[:,1:1+c])[0]; r=W[:,0]-Q@(Q.T@W[:,0]); best[i]=max(best[i],-.5*r@r-ld)
    return best[1]-best[0]
N0,N1=200,120; S0,S1=[],[]
for i in range(N0+N1):
    nights=np.sort(rng.choice(120,n,replace=False))+a+rng.uniform(-.15,.15,n); t=nights-57200
    if i<N0: y=np.linalg.cholesky(K(t,38.,9.6,10.,1.5,2.))@rng.normal(size=n); S0.append(score(t,y))      # no planets: the best spots-only fit
    else: y=model(nights,Z[rng.integers(len(Z))])[0]+np.linalg.cholesky(K(t,14.,9.5,40.,.6,4.))@rng.normal(size=n); S1.append(score(t,y))
S0,S1=np.array(S0),np.array(S1); c=np.percentile(S0,99); print('%d nights: spots-only score 50%% %.1f 99%% %.1f; with planets 5%% %.1f 50%% %.1f; planets beat the 99%% mark in %.0f%%; spots-only below the 5%% planet mark in %.0f%%'%(n,np.median(S0),c,np.percentile(S1,5),np.median(S1),100*(S1>c).mean(),100*(S0<np.percentile(S1,5)).mean()))
