"""Scan: does the star's velocity follow an orbit at the period and time of its dips?  python3 code/scan.py tables/scan_input.csv velocities out.csv
For each signal the period P and dip time T0 are held fixed; e and w are searched on a grid, K >= 0 and the mean velocity are solved.
score = drop in chi2 from a constant velocity to the best orbit, divided by max(1, reduced chi2 of the orbit).
null  = the best score at four wrong periods (0.91, 0.95, 1.05, 1.09 times P)."""
import csv,sys,os; sys.path.insert(0,os.path.dirname(__file__)); import numpy as np; from orbit import *; from velocities import load; from concurrent.futures import ProcessPoolExecutor
E,W=grid(np.r_[0,np.arange(.1,.86,.05)],np.arange(0,360,15)); f=lambda v:float(v) if v not in('','nan','--') else None
def one(a):
    r,folder=a; p=f'{folder}/{r["gaia_dr4"]}.csv'
    if not os.path.exists(p): return None
    t,v,s=load(p)
    if len(t)<10: return None
    P,T0,M=float(r['period_d']),float(r['mid_time_bjd']),f(r['host_mass']) or 1.; b=Fit(t,v,s,P,T0,E,W).solve(); N=[Fit(t,v,s,P*q,T0,E,W).solve()['score'] for q in(.91,.95,1.05,1.09)]; R,d=f(r['host_radius']),f(r['depth_ppm'])
    return dict(r,visits=len(t),score=round(b['score'],1),null=round(max(N),1),K=round(b['K'],2),K_err=round(b['eK'],2),e=round(b['e'],2),w=round(b['w']),chi2_red=round(b['chi2']/b['dof'],2),companion_mjup=round(float(companion_mass(P,b['K'],M,b['e']))*1047.57,1),companion_rjup=round(9.731*R*(d*1e-6)**.5,2) if R and d and d>0 else ''),N
if __name__=='__main__':
    L=list(csv.DictReader(open(sys.argv[1])))
    with ProcessPoolExecutor(3) as x: O=[o for o in x.map(one,[(l,sys.argv[2]) for l in L],chunksize=40) if o]
    n=np.array([q for _,N in O for q in N]); T=max(25,np.quantile(n,.999)); print('signals tested',len(O),'| wrong-period trials',len(n),'| threshold',round(T,1)); O=[o for o,_ in O]
    for o in O: o['detected']=int(o['score']>=T and o['K']/max(o['K_err'],1e-9)>=4 and o['chi2_red']<3 and o['score']>o['null'])
    O.sort(key=lambda o:(-o['detected'],-o['score'])); w=csv.DictWriter(open(sys.argv[3],'w'),O[0]); w.writeheader(); w.writerows(O); print('detected',sum(o['detected'] for o in O))
