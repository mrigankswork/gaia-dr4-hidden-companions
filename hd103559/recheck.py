"""Repeats the main tests of HD 103559 b from the small tables in data/. Needs numpy, pandas and scipy. A few seconds."""
import numpy as np,pandas as pd,os
here=os.path.dirname(os.path.abspath(__file__))+'/data/'; P=3.67913; W=2*np.pi
def wave(t,p): return np.c_[np.cos(W*t/p),np.sin(W*t/p)]
def lsq(A,y,w=None): w=np.ones(len(y)) if w is None else w; return np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]
rng=np.random.default_rng(1)
# 1. speeds: whole light, blue, red
d=pd.read_csv(here+'HD103559_nights.csv'); t=d.bjd_2400000.values-57000; Z=np.array([(d.instrument==g)*1. for g in sorted(d.instrument.unique())]).T
g=np.arange(1/20,1/1.2,1/8000/4); base=d.velocity_ms.values-Z@lsq(Z,d.velocity_ms.values); best=min(((base-np.c_[Z,wave(t,1/f)]@lsq(np.c_[Z,wave(t,1/f)],base)).std(),1/f) for f in g); print('1. %d nights, 2003 to 2025. best period between 1.2 and 20 days: %.4f d'%(len(d),best[1]))
A=np.c_[Z,wave(t,P)]; b=lsq(A,d.velocity_ms.values); ph=np.arctan2(b[-1],b[-2]); one=np.cos(W*t/P-ph); K=lambda c,i: lsq(np.c_[Z,one][i],d[c].values[i],1/d[c.replace('velocity','error')].values[i])[-1]; al=np.arange(len(d)); kb,kr=K('velocity_blue_ms',al),K('velocity_red_ms',al); S=[(lambda i:K('velocity_blue_ms',i)/K('velocity_red_ms',i))(rng.integers(len(d),size=len(d))) for _ in range(500)]; k=np.hypot(*b[-2:]); print('   swing %.1f m/s; blue %.1f, red %.1f; blue / red = %.3f +- %.3f'%(k,kb,kr,kb/kr,np.std(S))); print('   minimum mass %.2f Jupiters for a star of 0.96 Suns'%(k/28.4329*(P/365.25)**(1/3)*.962**(2/3)))
for c in('fwhm_ms','bisector_ms'): print('   %s swing at the same period: %.1f m/s'%(c[:-3],np.hypot(*lsq(A,d[c].values)[-2:])))
# 2. brightness
q=pd.read_csv(here+'HD103559_tess_6h.csv'); print('2. brightness, half swings in per cent, by TESS sector'); V=[]
for s,x in q.groupby('sector'):
    T=x.bjd_2400000.values-57000; y=x.brightness_percent.values; O=np.c_[x.orbit==0,x.orbit==1]*1.; B=np.c_[O,(T-T.mean())/10]; spin=np.hypot(*lsq(np.c_[B,wave(T,9.1),wave(T,4.55)],y)[3:5]); v=lsq(np.c_[B,wave(T,P)],y)[3:]; V.append(v); print('   sector %2d: 9.1-day spin %.2f, 3.679-day wave %.3f'%(s,spin,np.hypot(*v)))
V=np.array(V); print('   a steady 3.679-day wave in all sectors: %.3f +- %.3f'%(np.hypot(*V.mean(0)),np.hypot(*V.std(0,ddof=1))/np.sqrt(len(V))))
# 3. positions: the largest circle at the planet's period
g=pd.read_csv(here+'HD103559_gaia_visits.csv'); T=g.days.values; psi=np.radians(g.scan_angle_deg.values); s,c=np.sin(psi),np.cos(psi); yr=T/365.25; B=np.c_[s,c,yr*s,yr*c,g.parallax_factor]; w=1/np.hypot(g.error_mas.values,.011); th=W*T/P
for name,sg in(('one way round',1),('the other way',-1)):
    A=np.c_[B,np.cos(th)*s+sg*np.sin(th)*c,-np.sin(th)*s+sg*np.cos(th)*c]; x=lsq(A,g.position_mas.values,w)[5:]; C=np.linalg.inv((A*w[:,None]).T@(A*w[:,None]))[5:,5:]; lim=np.quantile(np.hypot(*rng.multivariate_normal(x,C,20000).T),.95)*1000; m=np.arange(1,300.); a=1000*22.689*((P/365.25)**2*(.962+m/1047.57))**(1/3)*m/1047.57/(.962+m/1047.57); print('3. circle on the sky, %s: %.0f micro-arcsec, below %.0f (95 %%): companion below %.0f Jupiters if seen from above'%(name,1000*np.hypot(*x),lim,np.interp(lim,a,m)))
