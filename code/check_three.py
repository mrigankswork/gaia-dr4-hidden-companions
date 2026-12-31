"""Rebuild the headline numbers of the three companions from data/ (about 10 seconds): python3 code/check_three.py"""
import sys; sys.path.insert(0,'code'); import numpy as np; from orbit import *; from velocities import load
S=[('165795955',79.34338,2459521.47570,.980),('199735531',31.308685,2458357.71631,1.074),('63940954',15.478645,2459122.61436,1.069)]  # period d, mid-dip BJD, host mass (Gaia FLAME, +-0.05 adopted)
E,W=grid(np.r_[0,np.arange(.02,.93,.03)],np.arange(0,360,7.5))
for tic,P,T0,M in S:
    rng=np.random.default_rng(1); t,v,s=load(f'data/rv_TIC{tic}.csv'); F=Fit(t,v,s,P,T0,E,W); r=F.solve(); print(f'\nTIC {tic}: {len(t)} visits, chi2 {F.c0:.1f} for a constant velocity, {r["chi2"]:.1f} for the orbit ({r["dof"]} degrees of freedom); score {r["score"]:.1f}')
    L=np.exp((r['gain']-r['gain'].max())/(2*r['scale']))/np.sqrt(np.maximum(r['xx'],1e-9))*(r['Kall']>0); q=rng.choice(len(L),20000,p=L/L.sum()); K=np.abs(r['Kall'][q]+rng.normal(size=20000)*np.sqrt(r['scale']/r['xx'][q])); e=np.abs(E[q,0]+rng.uniform(-.015,.015,20000)); m=companion_mass(P,K,rng.normal(M,.05,20000),e)
    for n,x,k in(('K km/s',K,1),('e',e,1),('mass, Suns',m,1),('mass, Jupiters',m,1047.57)): a,b,c=np.percentile(x*k,[16,50,84]); print(f'  {n:15s} {b:.3f} (+{c-b:.3f} -{b-a:.3f})')
    print('  chance of being below 0.075 / 0.080 Suns: %.0f%% / %.0f%%'%(100*(m<.075).mean(),100*(m<.08).mean()))
    print('  best score in 1,000 shuffles of the visit times: %.1f'%max(F.solve(rng.permutation(len(t)))['score'] for _ in range(1000)))
    f=np.arange(1/400,1/1.5,.12/np.ptp(t)); y=v/s
    def two(P): x=2*np.pi*t/P; A=np.c_[np.ones_like(x),np.cos(x),np.sin(x),np.cos(2*x),np.sin(2*x)]/s[:,None]; b,*_=np.linalg.lstsq(A,y,rcond=None); return F.c0-((y-A@b)**2).sum()
    z=np.array([two(1/x) for x in f]); j=int(z.argmax()); o=abs(f-f[j])>1/np.ptp(t); print('  velocities alone, 1.5-400 d (two harmonics): best period %.2f d (gain %.1f), next %.2f d (%.1f)'%(1/f[j],z[j],1/f[o][z[o].argmax()],z[o].max()))
