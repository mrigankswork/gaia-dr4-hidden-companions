"""TOI-4103: refit everything from the files in data/ in about half a minute.  python recheck.py   (numpy, pandas, scipy, rebound)
1. Does Gaia's orbit, untouched, explain the star's speeds?   2. Gaia + speeds.   3. Gaia + speeds + 30 transit times, with real gravity."""
import numpy as np, pandas as pd, pathlib
from scipy.optimize import least_squares
D=pathlib.Path(__file__).parent/'data'; AU=1.495978707e8; r=np.radians; G=6.674e-11; MSUN=1.989e30; MJ=1047.57; MSTAR=1.05
v=pd.read_csv(D/'neid_speeds.csv'); v=v[v.used==1]; t,y,s=v.bjd.values,v.speed_ms.values,v.err_ms.values
g=pd.read_csv(D/'gaia_dr4_orbit.csv').iloc[0]; tr=pd.read_csv(D/'transits.csv'); P1,T1=12.2740687,2459754.90273; REF=2457936.875   # Gaia DR4 reference time
def nu(M,e):
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(50): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
wave=lambda t,P,Tp,e,w: np.cos(nu(2*np.pi*(t-Tp)/P,e)+w)+e*np.cos(w)
def periastron(P,Tc,e,w): f=np.pi/2-w; E=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(f/2)); return Tc-P/(2*np.pi)*(E-e*np.sin(E))
swing=lambda a,plx,P,e,i: 2*np.pi*a/plx*AU*np.sin(r(i))/(P*86400*np.sqrt(1-e*e))*1e3
def mass(K,P,e,i,M=MSTAR):
    f=K**3*P*86400*(1-e*e)**1.5/(2*np.pi*G)/MSUN/np.sin(r(i))**3; m=(f*M*M)**(1/3)
    for _ in range(60): m=(f*(M+m)**2)**(1/3)
    return m*MJ
# Gaia values, errors, correlations (order of the archive: ra dec parallax pmra pmdec a omega node i e P Tp)
nm=['parallax','semi_major_axis','arg_periastron','pos_ascending_node','inclination','eccentricity','period','t_periastron']; c=np.array([float(x) for x in g.correlations.strip('()').split(',')]); C=np.eye(12); k=0
for j in range(1,12):
    for i in range(j): C[i,j]=C[j,i]=c[k]; k+=1
ix=[2,5,6,7,8,9,10,11]; mu=np.array([g[x] for x in nm]); sd=np.array([g[x+'_error'] for x in nm]); LI=np.linalg.inv(np.linalg.cholesky(C[np.ix_(ix,ix)]))
inner=lambda K,h,k_: K*wave(t,P1,periastron(P1,T1,h*h+k_*k_,np.arctan2(k_,h)),h*h+k_*k_,np.arctan2(k_,h))
outer=lambda q: swing(q[1],q[0],q[6],q[5],q[4])*wave(t,q[6],REF+q[7],q[5],r(q[2]))
# --- 1. inner planet alone, then with Gaia's orbit subtracted as it stands in the archive
def scatter(extra):
    best=min((least_squares(lambda x:(y-extra-x[3]-inner(*x[:3]))/np.hypot(s,8),[220,h,k_,np.mean(y-extra)],x_scale=[10,.1,.1,50],bounds=([0,-.9,-.9,-2e3],[900,.9,.9,2e3])) for h in (-.6,0,.5) for k_ in (-.4,.3)),key=lambda b:b.cost); return np.std(best.fun*np.hypot(s,8)),2*best.cost
for name,ex in (('inner planet only',0*t),("plus Gaia's orbit, not adjusted",outer(mu)),("the same orbit upside down",-outer(mu))): print('1. %-33s leftover scatter %4.0f m/s, chi2 %6.1f for %d nights'%((name,)+scatter(ex)+(len(t),)))
# --- 2. Gaia + speeds
def rs(x): q=mu+sd*x[:8]; return np.r_[LI@x[:8],(y-x[11]-inner(*x[8:11])-outer(q))/np.hypot(s,8)]
lo=np.r_[[-4]*8,0,-.9,-.9,-2e3]; hi=np.r_[[4]*8,900,.9,.9,2e3]; lo[5],hi[5]=(.02-mu[5])/sd[5],(.92-mu[5])/sd[5]
b2=least_squares(rs,np.r_[[0]*8,225,-.59,.26,0],bounds=(lo,hi),x_scale=np.r_[[1]*8,10,.1,.1,50])
def show(x,tag):
    q=mu+sd*x[:8]; e1=x[9]**2+x[10]**2; K=swing(q[1],q[0],q[6],q[5],q[4]); m1=x[8]*np.sqrt(1-e1*e1)*(P1*86400/(2*np.pi*G))**(1/3)*(MSTAR*MSUN)**(2/3)/1.898e27
    print(tag,'outer companion %.1f Jupiters, period %.0f d, oval %.2f, inclination %.0f deg, swing %.0f m/s | inner planet %.2f Jupiters, oval %.3f, swing %.0f m/s'%(mass(K,q[6],q[5],q[4]),q[6],q[5],q[4],K,m1,e1,x[8])); return q,e1,m1,mass(K,q[6],q[5],q[4])
show(b2.x,'2. Gaia + speeds:')
# --- 3. add the transit times; positions from a full gravity simulation (+z points to us)
import rebound
def times(q,e1,w1,m1,mo,dnode,ii=88.95,t0=2458690.,t1=2460760.):
    S=rebound.Simulation(); S.G=4*np.pi**2/365.25**2; S.add(m=MSTAR); a=lambda m,P:(S.G*(MSTAR+m)*P*P/(4*np.pi**2))**(1/3); Tp=periastron(P1,T1,e1,w1)
    S.add(m=m1/MJ,a=a(m1/MJ,P1),e=e1,inc=r(ii),omega=w1,Omega=0.,M=2*np.pi*(t0-Tp)/P1); S.add(m=mo/MJ,a=a(mo/MJ,q[6]),e=q[5],inc=r(q[4]),omega=r(q[2]),Omega=r(dnode),M=2*np.pi*(t0-REF-q[7])/q[6]); S.move_to_com(); p=S.particles; S.t=t0; T=[]; h=.25; x0=p[1].x-p[0].x
    while S.t<t1:
        S.integrate(S.t+h); x=p[1].x-p[0].x; b=S.t
        if x0*x<=0 and p[1].z>p[0].z:
            for _ in range(6): S.integrate(S.t-(p[1].x-p[0].x)/(p[1].vx-p[0].vx))
            T.append(S.t-p[0].z*.00577551833); S.integrate(b+1e-9)
        x0=p[1].x-p[0].x
    return np.array(T)
n=tr.n.values; w=1/tr.err_min.values; A=np.c_[np.ones(len(n)),n]*w[:,None]
def timing(T):   # average period and zero point are free, for every model
    m=pd.Series(T,np.round((T-T1)/P1).astype(int)).reindex(n).values; d=(tr.bjd.values-m)*1440*w; return d-A@np.linalg.lstsq(A,d,rcond=None)[0]
line=timing(T1+P1*np.arange(-85,85)); print('3. transit times against a straight line: chi2 %.1f for %d transits'%(line@line,len(n)))
def full(x): q=mu+sd*x[:8]; e1=x[9]**2+x[10]**2; K=swing(q[1],q[0],q[6],q[5],q[4]); m1=x[8]*np.sqrt(1-e1*e1)*(P1*86400/(2*np.pi*G))**(1/3)*(MSTAR*MSUN)**(2/3)/1.898e27; return q,e1,np.arctan2(x[10],x[9]),m1,mass(K,q[6],q[5],q[4])
for dn in (0,45,90,135,180):
    z=timing(times(*full(b2.x),dn)); q=full(b2.x)[0]; tilt=np.degrees(np.arccos(np.cos(r(88.95))*np.cos(r(q[4]))+np.sin(r(88.95))*np.sin(r(q[4]))*np.cos(r(dn)))); print('   orbit from step 2, not adjusted, orbits tilted by %3.0f deg: chi2 %.1f'%(tilt,z@z))
b3=least_squares(lambda x:np.r_[rs(x[:12]),timing(times(*full(x[:12]),x[12]))],np.r_[b2.x,8.],bounds=(np.r_[lo,-90],np.r_[hi,90]),x_scale=np.r_[[1]*8,10,.1,.1,50,10],diff_step=1e-3,max_nfev=40)
q,e1,m1,mo=show(b3.x[:12],'   all three together:'); z=timing(times(*full(b3.x[:12]),b3.x[12])); print('   transit times: chi2 %.1f; tilt between the orbits %.0f deg (best fit; the range is in README.md)'%(z@z,np.degrees(np.arccos(np.cos(r(88.95))*np.cos(r(q[4]))+np.sin(r(88.95))*np.sin(r(q[4]))*np.cos(r(b3.x[12]))))))
# the same test on 33 transit times that an outside survey measured with its own code (Exoplanet Science Lab, GitHub user pearsonkyle)
o=pd.read_csv(D/'outside_times.csv')
def outside(T,y=None): W=1/o.err_min.values; B=np.c_[np.ones(len(o)),o.n]*W[:,None]; d=(o.bjd.values-pd.Series(T,np.round((T-T1)/P1).astype(int)).reindex(o.n).values)*1440*W if y is None else y; return d-B@np.linalg.lstsq(B,d,rcond=None)[0]
clock=T1+P1*np.arange(-85,85); free=times(*full(b2.x),0.); c,f_=outside(clock),outside(free); gain=c@c-f_@f_; W=1/o.err_min.values; shift=(clock[np.round((free-T1)/P1).astype(int)+85]-free); sh=pd.Series(shift,np.round((free-T1)/P1).astype(int)).reindex(o.n).values*1440*W; rng=np.random.default_rng(1); hit=0
for _ in range(20000): k=rng.permutation(len(o)); q1=outside(None,c[k]); q2=outside(None,c[k]+sh); hit+=q1@q1-q2@q2>=gain
print('   outside survey, 33 transits it timed itself: regular clock chi2 %.1f, orbit from step 2 (no timing used) %.1f; shuffled times that gain as much: %d of 20000'%(c@c,f_@f_,hit))
# a star seen almost from above? same speeds, heavier body, every direction of the nodes
q0,e1_,w1_,m1_,_=full(b2.x)
for i in (76,30,14,10,7):
    m=mass(257.,1290.,.5,i); q0[4],q0[5],q0[6]=i,.5,1290.; best=1e9
    for dn in range(0,360,20):
        T=times(q0,e1_,w1_,m1_,m,dn); k=pd.Series(T,np.round((T-T1)/P1).astype(int)); k=k[~k.index.duplicated()].reindex(n)
        if not k.isna().any(): d=(tr.bjd.values-k.values)*1440*w; z=d-A@np.linalg.lstsq(A,d,rcond=None)[0]; best=min(best,z@z)
    print('   seen from %2d deg the companion would weigh %3.0f Jupiters (%.3f Suns): transit times chi2 %.0f at best'%(i,m,m/MJ,best))
np.savetxt(D/'best_fit.txt',np.r_[q,b3.x[8:]],header='parallax a omega node i e P Tp | K1 sqrt(e)cos(w) sqrt(e)sin(w) zero | node difference')
# --- 4. the same two orbits in blue light, red light and in the shape of the lines (speeds that we measured ourselves from the public files)
tp=periastron(P1,T1,e1,np.arctan2(b3.x[10],b3.x[9])); X=np.c_[np.ones(len(t)),wave(t,P1,tp,e1,np.arctan2(b3.x[10],b3.x[9])),outer(q)]
for name,col,k in (('blue half','blue_ms',1.5),('red half','red_ms',1.5),('line shape','line_shape_ms',2)):
    w=1/np.hypot(k*s,8)**2; C=np.linalg.inv((X*w[:,None]).T@X); b=C@((X*w[:,None]).T@v[col].values); z=max(1,np.sqrt((((v[col].values-X@b)**2*w).sum())/(len(t)-3))); print('4. %-10s: inner swing %4.0f +- %.0f m/s; outer swing %4.0f +- %.0f %% of the value above'%(name,b[1],z*C[1,1]**.5,100*b[2],100*z*C[2,2]**.5))
