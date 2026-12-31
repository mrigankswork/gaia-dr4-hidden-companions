"""20,000 orbits per star that fit the Gaia DR4 velocities at the TESS period and dip time, drawn in proportion to how well they fit. Used by predict.py and check.py."""
import sys; sys.path.insert(0,'code'); import numpy as np; from orbit import *; from velocities import load
E,W=grid(np.arange(0,.81,.02),np.arange(0,360,5)); N=20000
def draws(r,rng):
    """K, mean velocity, grid index and period of each draw, then the dip time and the score. The period may shift within its published error; the Gaia velocities then say which shifts fit.
    Errors grow by sqrt(reduced chi-square) if that is above 1. 0.3 km/s allows for the zero-point difference between Gaia and the ground instruments."""
    P,T0,sP=float(r['period_d']),float(r['mid_time_bjd']),float(r['period_err_d']); t,v,s=load(f"{r.get('folder','batch2')}/gaia_rv/TIC{r['tic']}.csv"); Z=np.linspace(-2.5,2.5,11); R=[]
    for z in Z: F=Fit(t,v,s,P+z*sP,T0,E,W); b=F.solve(); R.append((b['gain'],b['Kall'],b['xx'],(F.B*F.w).sum(1)/F.sw,b))
    b=R[5][4]; q=b['scale']; gain,Kb,xx,mean=[np.array([x[i] for x in R]) for i in range(4)]; lp=np.where(Kb>0,gain/2/q-.5*np.log(np.maximum(xx,1e-9))-Z[:,None]**2/2,-1e9); p=np.exp(lp-lp.max()).ravel(); j,k=np.divmod(rng.choice(p.size,N,p=p/p.sum()),len(E))
    K=np.abs(Kb[j,k]+rng.normal(size=N)*np.sqrt(q/xx[j,k])); g=F.vm-K*mean[j,k]+rng.normal(size=N)*np.sqrt(q/F.sw)+rng.normal(size=N)*.3; return K,g,k,P+Z[j]*sP,T0,b['score'],len(t)
def velocity(K,g,k,P,T0,bjd): return g+K*basis(((bjd-T0)/P)[:,None],E[k],W[k])[:,0]
