"""Fits HD 146817 with CORALIE alone and compares the result with HARPS, which the fit never sees. Needs numpy, pandas, scipy. About 10 seconds."""
import numpy as np,pandas as pd,os; from scipy.optimize import least_squares
here=os.path.dirname(os.path.abspath(__file__))+'/data/'; c=pd.read_csv(here+'HD146817_CORALIE_nights.csv'); h=pd.read_csv(here+'HD146817_HARPS_nights.csv'); t,v=c.bjd_2400000.values,c.velocity_ms.values; U=sorted(c.instrument.unique()); Z=np.c_[np.ones(len(c)),np.array([(c.instrument==u)*1. for u in U]).T]; pen=np.r_[0,np.full(len(U),1/20.)]
def kep(t,P,e,w,ph):
    M=2*np.pi*(((t-57000)/P-ph)%1); E=M+e*np.sin(M)
    for _ in range(50): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.cos(f+w)+e*np.cos(w)
jit={'C98':12.5,'C07':6.,'C14':6.,'C24':2.}; s=np.hypot(c.error_ms,c.instrument.map(jit)).values
def lin(X): A=np.c_[X,Z] if X is not None else Z; p=np.r_[np.zeros(A.shape[1]-len(pen)),pen]; Q=np.vstack([A/s[:,None],np.diag(p)]); y=np.r_[v/s,np.zeros(len(p))]; b=np.linalg.lstsq(Q,y,rcond=None)[0]; return b,y-Q@b
rng=np.random.default_rng(2); best=None
for _ in range(60):
    q=least_squares(lambda p:lin(kep(t,np.exp(p[0]),p[1],p[2],p[3]))[1],[np.log(rng.uniform(1500,5000)),rng.uniform(.1,.7),rng.uniform(-3,3),rng.uniform()],bounds=([np.log(1000),0,-7,-2],[np.log(9000),.9,7,3]))
    if best is None or q.cost<best.cost: best=q
P,e,w,ph=np.exp(best.x[0]),*best.x[1:]; K=abs(lin(kep(t,P,e,w,ph))[0][0]); print('CORALIE, %d nights: chi-squared %.0f without a planet, %.0f with one. Period %.0f days, e %.2f, swing %.1f m/s, minimum mass %.2f Jupiters (star 1.07 Suns)'%(len(c),(lin(None)[1]**2).sum(),2*best.cost,P,e,K,K/28.4329*np.sqrt(1-e*e)*(P/365.25)**(1/3)*1.07**(2/3)))
b=lin(kep(t,P,e,w,ph))[0][0]; F=lambda x:b*kep(x,P,e,w,ph); f=F(h.bjd_2400000.values); f-=f.mean(); y=(h.velocity_ms-h.velocity_ms.mean()).values; X=np.c_[np.ones(len(f)),f]; k=np.linalg.lstsq(X,y,rcond=None)[0]; r=y-X@k; er=np.sqrt(np.linalg.inv(X.T@X)[1,1]*r.var(ddof=2)); print('HARPS, %d nights never used in the fit: size of the predicted rise %.2f +- %.2f (1 = as predicted), scatter left %.1f m/s'%(len(h),k[1],er,r.std()))
d=np.arange(61400,61900,1.); print('largest speed near MJD %d, then a fall of %.0f m/s between 1 February and 1 August 2027'%(d[F(d).argmax()],F(np.array([61437.]))[0]-F(np.array([61618.]))[0]))
