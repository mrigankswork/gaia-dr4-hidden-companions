"""Slow evolution of the inner orbit under the outer companion: quadrupole + octupole (Liu, Munoz & Lai 2015 potential) + general relativity. 
python orbit_history.py check   compares it with a direct simulation (needs rebound)
python orbit_history.py draws 1 90   follows 90 allowed systems from data/draws_all_data.csv (seed 1), about a minute
python orbit_history.py tilted 1 60  the same, only for tilts of 30 to 60 degrees, the edge of what is allowed"""
import numpy as np,pandas as pd,pathlib,sys,time; from scipy.integrate import solve_ivp
G=4*np.pi**2; C=63241.077
def unit(i,O,w):
    Rz=lambda a:np.array([[np.cos(a),-np.sin(a),0],[np.sin(a),np.cos(a),0],[0,0,1]]); Rx=lambda a:np.array([[1,0,0],[0,np.cos(a),-np.sin(a)],[0,np.sin(a),np.cos(a)]]); R=Rz(O)@Rx(i)@Rz(w); return R@[1,0,0],R@[0,0,1]
def run(M,m1,m2,P1,P2,e1,e2,i1,i2,w1,w2,dO,T,gr=True,n=1500,e0=None):
    r=np.radians; a1=((M+m1)*(P1/365.25)**2)**(1/3); a2=((M+m1+m2)*(P2/365.25)**2)**(1/3); u1,l1=unit(r(i1),0.,r(w1)); u2,n2=unit(r(i2),r(dO),r(w2)); e1=e1 if e0 is None else e0
    M1=M+m1; nn=np.sqrt(G*M1/a1**3); k=nn*(m2/M1)*(a1/(a2*np.sqrt(1-e2*e2)))**3; eo=(M-m1)/M1*a1/a2*e2/(1-e2*e2); g=3*G*M1/(C*C*a1)*nn if gr else 0.
    def f(t,y):
        j,e=y[:3],y[3:]; jn,en,eu,ju=j@n2,e@n2,e@u2,j@u2; ee=e@e; c=15*eo/64
        dj=-6/8*jn*n2+c*(10*eu*jn*n2+10*en*(ju*n2+jn*u2)); de=(-12*e+30*en*n2)/8+c*(u2*(8*ee-1-35*en*en+5*jn*jn)+eu*(16*e-70*en*n2)+10*jn*ju*n2)
        # Milankovitch equations, potential in units of mu sqrt(G M1 a1) k
        jd=-k*(np.cross(dj,j)*-1+np.cross(de,e)*-1); ed=-k*(np.cross(dj,e)*-1+np.cross(de,j)*-1); jj=np.sqrt(j@j); return np.r_[jd,ed+g/(jj**2)*np.cross(j/jj,e)]
    s=solve_ivp(f,(0,T),np.r_[np.sqrt(1-e1*e1)*l1,e1*u1],method='DOP853',rtol=1e-9,atol=1e-11,t_eval=np.linspace(0,T,n)); E=np.linalg.norm(s.y[3:],axis=0); J=s.y[:3]/np.linalg.norm(s.y[:3],axis=0); return s.t,E,np.degrees(np.arccos(np.clip(J.T@n2,-1,1))),1/k,eo,g
def nbody(M,m1,m2,P1,P2,e1,e2,i1,i2,w1,w2,dO,T,n=300):
    import rebound; r=np.radians; s=rebound.Simulation(); s.G=G; a1=((M+m1)*(P1/365.25)**2)**(1/3); a2=((M+m1+m2)*(P2/365.25)**2)**(1/3); s.add(m=M); s.add(m=m1,a=a1,e=e1,inc=r(i1),omega=r(w1),Omega=0); s.add(m=m2,a=a2,e=e2,inc=r(i2),omega=r(w2),Omega=r(dO)); s.move_to_com(); s.integrator='whfast'; s.dt=P1/365.25/24; 
    try: s.integrator.safe_mode=0
    except Exception: pass
    t=np.linspace(0,T,n); E=[]
    for x in t: s.integrate(x,exact_finish_time=0); E.append(s.particles[1].e)
    return t,np.array(E)
MJ=1/1047.57
if __name__=='__main__':
    p=dict(M=1.05,m1=2.44*MJ,m2=12.8*MJ,P1=12.27407,P2=1295.,e1=.425,e2=.5,i1=88.95,i2=76.,w1=156.,w2=182.,dO=17.)
    if sys.argv[1]=='check':
        t0=time.time(); t,E,I,tk,eo,g=run(**p,T=4e4,gr=False,n=300); tn,En=nbody(**p,T=4e4); print('t_LK %.0f yr, eps_oct %.3f, GR %.1e rad/yr, GR/LK %.2f'%(tk,eo,g,g*tk)); print('tilt now %.1f'%I[0],'secular e',E.min().round(3),E.max().round(3),'nbody e',En.min().round(3),En.max().round(3),'rms diff %.3f'%np.std(E-En),'sec %.0f'%(time.time()-t0)); print('sec',E[::30].round(3)); print('nbo',En[::30].round(3))
    else:
        seed,N=int(sys.argv[2]),int(sys.argv[3]); rng=np.random.default_rng(seed); D=pd.read_csv(pathlib.Path(__file__).parent/'data'/'draws_all_data.csv'); w=D.weight.values if sys.argv[1]=='draws' else ((D.tilt_deg>30)&(D.tilt_deg<60)).values*1.; O=[]
        for j in rng.choice(len(D),N,p=w/w.sum()):
            z=D.iloc[j]; t,E,I,tk,eo,g=run(M=z.star_mass,m1=2.44*MJ,m2=z.outer_mass_mj*MJ,P1=12.27407,P2=z.outer_period_d,e1=z.inner_ecc,e2=z.outer_ecc,i1=z.inner_inclination,i2=z.inclination,w1=z.inner_omega,w2=z.outer_omega,dO=z.node_diff,T=4e5,n=1200); x=E-np.median(E); O.append((z.tilt_deg,E.min(),E.max(),4e5/max(np.sum((x[1:]>0)&(x[:-1]<=0)),1)))
        O=np.array(O); print(sys.argv[1],'seed',seed,':',len(O),'systems, 400,000 years each; middle and 68% range')
        for n,i in (('tilt now (deg)',0),('least oval',1),('most oval',2),('years per cycle',3)): print('  %-20s %.4g (%.4g to %.4g)'%((n,)+tuple(np.percentile(O[:,i],[50,16,84]))))
        print('  least oval of all: %.3f; systems that pass through a nearly round shape (below 0.1): %d of %d'%(O[:,1].min(),(O[:,1]<.1).sum(),len(O)))
