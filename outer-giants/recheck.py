"""Refits the nightly speeds of four stars with simple least squares (no positions). Needs numpy, pandas and scipy. About a minute.
Extra scatter: 7 m/s for CORALIE, 2.5 m/s for HARPS. Each instrument period has its own offset with a 20 m/s penalty (HD 44219 and HD 190647: 2 m/s, see README)."""
import numpy as np,pandas as pd,os
from scipy.optimize import least_squares
here=os.path.dirname(os.path.abspath(__file__))
def kepler(t,P,e,phase):
    M=2*np.pi*(((t-2455000)/P-phase)%1); E=M+e*np.sin(M)
    for _ in range(50): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.c_[np.cos(f)+e,np.sin(f)]
def fit(d,ranges,pen,seed=0,starts=40):
    t,v,g=d.bjd.values,d.velocity.values,d.instrument.values; s=np.hypot(d.error,np.where(pd.Series(g).str[0]=='C',7.,2.5)); U=sorted(set(g)); tel=sorted({u[0] for u in U}); rng=np.random.default_rng(seed)
    base=np.array([[1.*(x[0]==k) for k in tel]+[1.*(x==u) for u in U] for x in g]); pr=np.r_[np.zeros(len(tel)),np.full(len(U),1/pen)]
    def res(p,full=False):
        A=np.hstack([kepler(t,np.exp(p[3*k]),p[3*k+1],p[3*k+2]) for k in range(len(ranges))]+[base]); w=np.r_[np.zeros(2*len(ranges)),pr]; Q=np.vstack([A/np.asarray(s)[:,None],np.diag(w)]); y=np.r_[v/s,np.zeros(len(w))]; b=np.linalg.lstsq(Q,y,rcond=None)[0]; return (y-Q@b,b) if full else y-Q@b
    lo=np.array(sum([[np.log(a),0,-.6] for a,_ in ranges],[])); hi=np.array(sum([[np.log(b),.9,1.6] for _,b in ranges],[])); best=None
    for _ in range(starts):
        q=least_squares(res,lo+(hi-lo)*rng.uniform(.05,.8,len(lo)),bounds=(lo,hi),max_nfev=150)
        if best is None or q.cost<best.cost: best=q
    b=res(best.x,True)[1]; return 2*best.cost,[(np.exp(best.x[3*k]),best.x[3*k+1],np.hypot(*b[2*k:2*k+2])) for k in range(len(ranges))]
for star,P,pen in(('HD216770',116.05,20.),('HD128356',290.7,20.),('HD44219',472.7,2.),('HD190647',870.6,2.)):
    d=pd.read_csv(f'{here}/data/{star}_nights.csv'); inner=(P*.985,P*1.015); c1,p1=fit(d,[inner],pen); c2,p2=min((fit(d,[inner,r],pen) for r in((1000,4500),(4000,40000))),key=lambda x:x[0])
    print(f'{star}: {len(d)} nights. chi-squared with the known planet only {c1:.0f}, with an outer companion {c2:.0f}')
    for n,(a,e,k) in zip('bc',p2): print(f'   {n}: {a:.1f} days, e {e:.2f}, swing {k:.1f} m/s'+('  (at the edge of the allowed range)' if a>39000 else ''))
