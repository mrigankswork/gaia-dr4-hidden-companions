"""Recheck the main velocity numbers from data/*.csv. Needs numpy, pandas, scipy. About one minute. Run: python3 recheck.py
This is a simple least-squares version, not the full fit with Gaia positions (that is code/jfit.py)."""
import numpy as np, pandas as pd
from scipy.optimize import least_squares
TAU=2*np.pi; ZERO={'C98':-51.,'C07':0.,'C14':2.5,'C24':8.}   # CORALIE zero points measured on other stars, good to about 10 m/s
def kepler(t,P,e,w,tp):
    M=TAU*(((t-tp)/P)%1); E=M+e*np.sin(M)
    for _ in range(50): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.cos(f+w),e*np.cos(w)
class Star:
    def __init__(s,name):
        d=pd.read_csv(f'data/{name}_CORALIE_nights.csv'); s.t=d.bjd_2400000.values; s.i=d.instrument.values; s.v=d.velocity_ms.values-d.instrument.map(ZERO).values; s.v-=np.median(s.v)
        s.I=sorted(set(s.i)); s.s=np.hypot(d.formal_error_ms.values,7.); s.B=np.array([(s.i==x)*1. for x in s.I]).T
    def solve(s,shape):                                   # linear part: speeds of each orbit + zero points (20 m/s freedom around a common value)
        A=np.c_[shape,np.ones(len(s.t)),s.B]; n=shape.shape[1]; pr=np.r_[np.zeros(n+1),np.full(len(s.I),1/20.)]
        X=np.vstack([A/s.s[:,None],np.diag(pr)]); y=np.r_[s.v/s.s,np.zeros(len(pr))]; b=np.linalg.lstsq(X,y,rcond=None)[0]; return b,y-X@b
    def orbits(s,p):
        C=[]
        for k in range(len(p)//4): lP,a,b,ph=p[4*k:4*k+4]; e=min(a*a+b*b,.9); w=np.arctan2(b,a); P=np.exp(lP); c,ec=kepler(s.t,P,e,w,57000+ph*P); C.append(c+ec)
        return np.array(C).T
    def fit(s,periods):                                   # periods: list of starting periods, one per companion; many starting shapes
        best=None; rng=np.random.default_rng(1)
        for _ in range(40):
            p0=np.concatenate([[np.log(P),rng.normal(0,.35),rng.normal(0,.35),rng.uniform()] for P in periods]); lo=np.concatenate([[np.log(P)-.25,-.9,-.9,-2] for P in periods]); hi=np.concatenate([[np.log(P)+.25,.9,.9,3] for P in periods])
            r=least_squares(lambda p:s.solve(s.orbits(p))[1],np.clip(p0,lo+1e-3,hi-1e-3),bounds=(lo,hi),max_nfev=60)
            if best is None or r.cost<best.cost: best=r
        b,_=s.solve(s.orbits(best.x)); return 2*best.cost,[(np.exp(best.x[4*k]),best.x[4*k+1]**2+best.x[4*k+2]**2,abs(b[k])) for k in range(len(periods))],best.x,b
def mass(P,e,K,M): return K/28.4329*np.sqrt(1-e*e)*(P/365.25)**(1/3)*M**(2/3)
def line(s): return float((s.solve(np.zeros((len(s.t),0)))[1]**2).sum())
if __name__=='__main__':
    a=Star('HD823'); c,o,x,b=a.fit([5300]); P,e,K=o[0]; print(f'HD 823: {len(a.t)} nights, chi2 {line(a):.0f} without a planet, {c:.0f} with one: {P:.0f} d, e {e:.2f}, swing {K:.1f} m/s, at least {mass(P,e,K,.87):.2f} Jupiters')
    for nm in('HARPS','NIRPS'):
        h=pd.read_csv(f'data/HD823_{nm}_nights.csv'); t,v=h.bjd_2400000.values,h.velocity_ms.values; yr=(t-t.mean())/365.25; q=np.polyfit(yr,v,1); err=np.std(v-np.polyval(q,yr),ddof=2)/np.sqrt((yr**2).sum())
        T=a.t; a.t=t; m=a.orbits(x)[:,0]*b[0]; a.t=T; print(f'   {nm}: {len(t)} nights, CORALIE orbit predicts {np.polyfit(yr,m,1)[0]:.1f} m/s per year, measured {q[0]:.1f} +- {err:.1f}')
    a=Star('HD24045'); c,o,*_=a.fit([1460]); P,e,K=o[0]; print(f'HD 24045: {len(a.t)} nights, chi2 {line(a):.0f} without a planet, {c:.0f} with one: {P:.0f} d, e {e:.2f} (poorly known), swing {K:.1f} m/s, at least {mass(P,e,K,.84):.2f} Jupiters')
    a=Star('HD136257'); c1=min(a.fit([p])[0] for p in(3000,5000,7000)); print(f'HD 136257: {len(a.t)} nights, chi2 {line(a):.0f} without a planet, {c1:.0f} with one planet')
    for P0 in(415,837,207,334):
        c,o,*_=min((a.fit([P0,q]) for q in(4500,7000)),key=lambda r:r[0]); (P,e,K),(P2,e2,K2)=o; print(f'   two planets, inner near {P0}: chi2 {c:.0f}; inner {P:.1f} d, e {e:.2f}, {K:.1f} m/s, at least {mass(P,e,K,1.1):.2f} Jupiters; outer {P2:.0f} d, {K2:.0f} m/s')
