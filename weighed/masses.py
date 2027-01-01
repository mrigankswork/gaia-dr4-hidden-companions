"""Masses, sizes and densities of the five planets.   python3 weighed/masses.py   (about 1 minute; reads velocities.csv and stars.csv, writes results.csv)"""
import csv,sys; sys.path[:0]=['code','survey']; import numpy as np; from fit import *; from scipy.optimize import least_squares; from multiprocessing import Pool
rd=lambda p:list(csv.DictReader(open(p))); q=lambda x:np.percentile(x,[15.87,50,84.13])
def two(rows,sg,P2=10.863):
    """TOI-2673: circular inner orbit at the TESS period and time, plus a second circular orbit with free period and time"""
    t,v,s,ins,g=prep(rows); P,T0=float(sg['period_d']),float(sg['mid_time_bjd']); best=None
    for j in(.002,.003,.004,.005,.006):
        for d in range(0,11,2):
            f=lambda p:(v-p[0]*-np.sin(2*np.pi*(t-T0)/P)-p[1]-p[2]*-np.sin(2*np.pi*(t-p[4])/p[3]))/np.hypot(s,j); r=least_squares(f,[.008,0,.007,P2,t[0]+d],x_scale=[.001,.001,.001,.005,.3]); L=-r.cost-.5*np.log(s*s+j*j).sum()
            if r.x[0]>0 and r.x[2]>0 and(best is None or L>best[0]): best=(L,r,j)
    L,r,j=best; C=np.linalg.inv(r.jac.T@r.jac); return r.x,C,j
def one(sg):
    rows=[r for r in rd('weighed/velocities.csv') if r['tic']==sg['tic'] and r['usable']=='1']; o=star(rows,sg,(),10000); rng=np.random.default_rng(3); n=20000; R=rng.normal(float(sg['host_radius_sun']),float(sg['host_radius_err_sun']),n); own=sg.get('size_ratio'); k=float(own) if own else float(sg['listed_radius_earth'])/float(sg['listed_host_radius_sun'])/109.08; ek=float(sg['size_ratio_err'])/k if own else .03
    dil=1.03 if sg['signal']=='TOI2673.01' else 1.; rp=k*R*109.08*dil*rng.normal(1,ek,n)   # size ratio measured from the TESS dips if stars.csv has one (see size-check/), else the TOI list with 3%; TOI-2673 is diluted by its neighbour (about 5% of the light)
    if sg['signal']=='TOI2673.01':
        x,C,j=two(rows,sg); D=rng.multivariate_normal(x,C,n); M=rng.normal(float(sg['host_mass_sun']),float(sg['host_mass_err_sun']),n); m=companion_mass(float(sg['period_d']),D[:,0],M,0)*317.83*1047.57; m2=companion_mass(D[:,3],D[:,2],M,0)*317.83*1047.57; a,b,c=q(D[:,0]*1000); o.update(K_m_s='%.1f'%b,K_err='%.1f'%((c-a)/2)); a,b,c=q(m); o.update(second_signal='P %.3f +- %.3f d, K %.1f +- %.1f m/s, minimum mass %.1f +- %.1f Earths, crosses at BJD %.2f +- %.2f, extra scatter %.0f m/s'%(x[3],C[3,3]**.5,1000*x[2],1000*C[2,2]**.5,m2.mean(),m2.std(),x[4],C[4,4]**.5,1000*j))
    else:
        a,b,c=[float(o[x]) for x in('mass_earth_lo68','mass_earth_median','mass_earth_hi68')]; m=b+rng.standard_normal(n)*(c-a)/2
    d=m/rp**3*5.513; r_,d_=q(rp),q(d); return dict(signal=sg['signal'],spectra=o['spectra'],period_d=sg['period_d'],K_m_s=o['K_m_s'],K_err=o['K_err'],K_marg='%s to %s'%(o['K_lo68'],o['K_hi68']),wrong_periods_as_good='%.0f of 10000'%(float(o['wrong_period_rate'])*10001-1),mass_earth='%.1f'%b,mass_lo='%.1f'%a,mass_hi='%.1f'%c,radius_earth='%.2f'%r_[1],radius_err='%.2f'%((r_[2]-r_[0])/2),density_g_cm3='%.2f'%d_[1],density_lo='%.2f'%d_[0],density_hi='%.2f'%d_[2],best_e=o['e'],extra_scatter_m_s=o['extra_scatter_m_s'],bisector_p=o['bisector_p'],width_p=o['width_p'],second_signal=o.get('second_signal',''))
if __name__=='__main__':
    with Pool(4) as p: O=p.map(one,rd('weighed/stars.csv'),chunksize=1)
    w=csv.DictWriter(open('weighed/results.csv','w',newline=''),O[0],lineterminator='\n'); w.writeheader(); w.writerows(O); [print({k:v for k,v in o.items() if v}) for o in O]
