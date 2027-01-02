# For many orbits that fit JS 196: how long do they last (up to yrs)? Saves parameters, fit quality, survival time, MEGNO
import numpy as np,rebound,sys,time
inc=float(sys.argv[1]); seed=int(sys.argv[2]); yrs=float(sys.argv[3]); lim=float(sys.argv[4]); rng=np.random.default_rng(seed)
C=np.concatenate([(lambda a:a[rng.choice(len(a),3000)])(np.load(f'k196_{i}.npy')) for i in (1,2,5,7,8)]); C=C[C[:,-1]>C[:,-1].max()-14]; t00=time.time(); R=[]
while time.time()-t00<lim:
    d=C[rng.integers(len(C))]; M=.86; s=rebound.Simulation(); s.units=('AU','yr','Msun'); s.add(m=M)
    for j in range(2):
        lp,a1,a2,tp,K=d[5*j:5*j+5]; P=np.exp(lp); e=a1*a1+a2*a2; w=np.arctan2(a2,a1); m=K*np.sqrt(1-e*e)/28.4329*(P/365.25)**(1/3)*M**(2/3)/np.sin(np.radians(inc))*9.5458e-4; s.add(m=m,P=P/365.25,e=e,omega=w,M=-2*np.pi*tp)
    s.move_to_com(); s.integrator='whfast'; s.dt=s.particles[1].P/25; a0=[p.a for p in s.particles[1:]]; T=0
    for T in np.linspace(yrs/40,yrs,40):
        s.integrate(T,exact_finish_time=0); o=s.particles[1:]
        if any(not abs(p.a/a-1)<.1 or not p.e<.9 for p,a in zip(o,a0)): break
    else: T=np.inf
    R.append(np.r_[d,T])
np.save(f'stab2_{int(inc)}_{seed}.npy',np.array(R))
