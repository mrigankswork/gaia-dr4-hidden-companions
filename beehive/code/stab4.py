# one million years for rounder orbits that fit as well as the best
import numpy as np,rebound,sys,time,glob
k=int(sys.argv[1]); R=np.concatenate([np.load(f'stab2_90_{s}.npy') for s in (1,2,3,4)]); T=R[:,-1]; L=R[:,-2]; z=lambda j:(R[:,5*j+1]**2+R[:,5*j+2]**2)*np.exp(1j*np.arctan2(R[:,5*j+2],R[:,5*j+1])); er=abs(z(0)-z(1)); q=np.where(np.isinf(T)&(er<.25))[0]; q=q[np.argsort(-L[q])][:12][(k-31)::3]; out=[]
for i in q:
    d=R[i]; M=.86; s=rebound.Simulation(); s.units=('AU','yr','Msun'); s.add(m=M)
    for j in range(2):
        lp,a1,a2,tp,K=d[5*j:5*j+5]; P=np.exp(lp); e=a1*a1+a2*a2; m=K*np.sqrt(1-e*e)/28.4329*(P/365.25)**(1/3)*M**(2/3)*9.5458e-4; s.add(m=m,P=P/365.25,e=e,omega=np.arctan2(a2,a1),M=-2*np.pi*tp)
    s.move_to_com(); s.integrator='whfast'; s.dt=s.particles[1].P/20; a0=[p.a for p in s.particles[1:]]; T=np.inf
    for tt in np.linspace(1e4,1e6,100):
        s.integrate(tt,exact_finish_time=0); o=s.particles[1:]
        if any(not abs(p.a/a-1)<.1 or not p.e<.9 for p,a in zip(o,a0)): T=tt; break
    print('orbit %d quality %.1f relative e %.2f lasts %s yr'%(i,L[i],er[i],'1,000,000+' if np.isinf(T) else '%.0f'%T),flush=True)
