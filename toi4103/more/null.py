"""How often does a Gaia orbit of some OTHER star, or the right orbit with a random time of closest approach, explain the drift as well?"""
from lib import *; import sys; k=int(sys.argv[1]); rng=np.random.default_rng(k); g=G0.iloc[0]; K=Kout(g.semi_major_axis,g.parallax,g.period,g.eccentricity,g.inclination); L0=best(0*t)[0]; o=K*rvk(t,g.period,REF+g.t_periastron,g.eccentricity,np.radians(g.arg_periastron)); L1=best(o)[0]; a=[];b=[]
for i in range(150):
    x=K*rvk(t,g.period,REF+rng.uniform(0,g.period),g.eccentricity,np.radians(g.arg_periastron))*rng.choice([-1,1]); a.append(best(x)[0])
    P=np.exp(rng.uniform(np.log(300),np.log(3000))); e=rng.uniform(0,.8); KK=K*(g.period/P)**(1/3)*np.sqrt(1-g.eccentricity**2)/np.sqrt(1-e*e); x=KK*rvk(t,P,REF+rng.uniform(0,P),e,rng.uniform(0,6.28)); b.append(best(x)[0])
np.save(f'null{k}.npy',np.array([a,b])); print(k,round(L0,1),round(L1,1),'random time',np.mean(np.array(a)>=L1),'random orbit',np.mean(np.array(b)>=L1))
