"""How small a companion can the scan see? Adds made-up orbits to real Gaia velocities and counts how many the scan finds.
python3 code/inject.py tables/scan_results.csv velocities tables/injections.csv   (needs the velocities from fetch_velocities.py; about 30 seconds)
Noise: the star's own velocities and errors, shuffled over its visit times, so any real orbit is destroyed. Orbit: the signal's real period, dip time and host mass; companion mass log-uniform from 8 to 300 Jupiters; e uniform from 0 to 0.6; random orientation; seen edge-on.
A made-up orbit counts as found only if it passes the scan's own four rules, with the scan's own threshold (34.1). The same shuffled stars with nothing added give the false alarm rate."""
import csv,sys,os; sys.path.insert(0,os.path.dirname(__file__)); import numpy as np; from orbit import *; from velocities import load; from scan import E,W; from concurrent.futures import ProcessPoolExecutor
T=34.1; N=6000
def swing(P,m,M,e): return m/((M+m)**(2/3))/((1.036149e-7*P)**(1/3)*(1-e*e)**.5)  # K in km/s
def passes(t,v,s,P,T0):
    b=Fit(t,v,s,P,T0,E,W).solve(); ok=b['score']>=T and b['K']/max(b['eK'],1e-9)>=4 and b['chi2']/b['dof']<3
    return bool(ok and b['score']>max(Fit(t,v,s,P*q,T0,E,W).solve()['score'] for q in(.91,.95,1.05,1.09))),b
def one(a):
    i,r,folder=a; rng=np.random.default_rng([2026,i]); t,v,s=load(f'{folder}/{r["gaia_dr4"]}.csv'); P,T0,M=float(r['period_d']),float(r['mid_time_bjd']),float(r['host_mass'] or 1); o=rng.permutation(len(t)); v,s=v[o],s[o]
    m=np.exp(rng.uniform(np.log(8),np.log(300))); e=rng.uniform(0,.6); w=rng.uniform(0,2*np.pi); K=swing(P,m/1047.57,M,e); y=v+K*basis((t-T0)/P,np.array([[e]]),np.array([[w]]))[0]
    hit,b=passes(t,y,s,P,T0); false,_=passes(t,v,s,P,T0)
    return dict(tic=r['tic'],gmag=r['gmag'],visits=len(t),period_d=r['period_d'],mass_mjup=round(m,2),e=round(e,3),w=round(np.degrees(w)),K=round(K,3),found=int(hit),score=round(b['score'],1),fitted_mass_mjup=round(float(companion_mass(P,b['K'],M,b['e']))*1047.57,2),found_with_nothing_added=int(false))
if __name__=='__main__':
    R=[r for r in csv.DictReader(open(sys.argv[1])) if r['detected']=='0' and os.path.exists(f'{sys.argv[2]}/{r["gaia_dr4"]}.csv')]; rng=np.random.default_rng(1); L=[R[k] for k in rng.integers(0,len(R),N)]
    with ProcessPoolExecutor(3) as x: O=list(x.map(one,[(i,r,sys.argv[2]) for i,r in enumerate(L)],chunksize=40))
    w=csv.DictWriter(open(sys.argv[3],'w',newline=''),O[0],lineterminator='\n'); w.writeheader(); w.writerows(O)
