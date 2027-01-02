"""Recomputes the main numbers from the files in data/. Needs numpy. usage: python3 recheck.py"""
import numpy as np
d=np.genfromtxt('data/orders.csv',delimiter=',',names=True); w=d['wavelength_A']; g=np.genfromtxt('data/gaia-forecast.csv',delimiter=',',names=True)
B=dict(blue=(4880,5350),green=(5350,5860),red=(6060,6850))
def mean(c,lo,hi):
    m=(w>lo)&(w<hi)&np.isfinite(d[c])&(d[c+'_err']<90); v,e=d[c][m],d[c+'_err'][m]; u=np.median(v)
    for _ in range(20): q=abs(v-u)<3.5*np.hypot(e,10); u=np.average(v[q],weights=1/e[q]**2)
    k=1/e[q]**2; return u,k.sum()**-.5*max(1,np.sqrt(np.mean((v[q]-u)**2*k)))
def col(c): return np.array([mean(c,*b) for b in B.values()])
def line(name,c,zero=0.,extra=0.,floor=0.):
    r=col(c); v=r[:,0]-zero-extra; e=np.hypot(r[:,1],floor); m=np.average(v,weights=1/e**2); print('%-50s'%name,'  '.join('%6.1f +- %4.1f'%x for x in zip(v,r[:,1])),'  mean %6.1f'%m); return m
print('change in m/s'.ljust(51),'4900-5350 A     5350-5900 A     6000-6900 A   (errors: scatter between strips)')
sm=col('sun_may_minus_march')[:,0]; sf=col('sun_may_minus_feb')[:,0]; sfm=col('sun_march_minus_feb')[:,0]
line('TOI-1260, March to May, raw','toi1260_may_minus_march'); line('the Sun, March to May','sun_may_minus_march'); D=line('TOI-1260, March to May, corrected','toi1260_may_minus_march',sm,8.5)
j=(col('gj380_june_minus_feb')[:,0]+col('toi1184_june_minus_feb')[:,0]+col('hd9407_june_minus_feb')[:,0])/3-(sfm+col('hd32147_march_minus_feb')[:,0])/2
line('TOI-1260, March to June, raw','toi1260_june_minus_march'); line('TOI-1260, March to June, corrected with stars','toi1260_june_minus_march',j,7.0)
print('controls across the service mission, minus the Sun (11 Feb to 17/18 May):'); L=[]
for n,c in(('GJ 380 (K7), February to May','gj380_may_minus_feb'),('GJ 380 (K7), February to June','gj380_june_minus_feb'),('GJ 414 B (M1), February to May','gj414b_may_minus_feb'),('TOI-1184 (K, faint), February to May','toi1184_may_minus_feb'),('TOI-1184 (K, faint), February to June','toi1184_june_minus_feb'),('HD 166620 (K2), 28 February to June','hd166620_june_minus_feb')): L.append(line('  '+n,c,sf,0.,3.))
s=np.sqrt(np.mean(np.square(L))); print('  scatter of these six: %.0f m/s'%s)
line('  not in the rule: HD 127334, 28 February to May','hd127334_may_minus_feb',sf,0.,3.); line('  not in the rule: HD 9407, 19 February to June','hd9407_june_minus_feb',sf,0.,3.)
line('HD 32147 minus the Sun, February to 7 March','hd32147_march_minus_feb',sfm)
t=np.hypot(14,s); print('jump of TOI-1260: %.0f +- %.0f m/s, %.1f times its error'%(D,t,D/t)); x=g['may_minus_march_mps']
for e in(t,1.5*t): print('ln Bayes factor, Gaia orbit against no change, error %.0f m/s: %.1f'%(e,np.log(np.mean(np.r_[np.exp(-.5*((D-x)/e)**2),np.exp(-.5*((D+x)/e)**2)])/np.exp(-.5*(D/e)**2))))
print('share of Gaia-only forecasts at least this large: %.1f %%'%(100*np.mean(abs(x)>=D)))
