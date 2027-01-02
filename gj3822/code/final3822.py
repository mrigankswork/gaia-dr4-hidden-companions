import sys,json,hs; sys.argv=['x','none']; import numpy as np,pandas as pd; from astropy.time import Time
C=np.concatenate([np.load(f'gp_{k}.npy') for k in '12']); rng=np.random.default_rng(3); C=C[rng.choice(len(C),6000)]; P=np.exp(C[:,0]); e=C[:,1]**2+C[:,2]**2; K=C[:,4]; M=np.clip(rng.normal(.58,.06,6000),.35,None); m=K*np.sqrt(1-e*e)/203.3*(P/365.25)**(1/3)*M**(2/3)*317.83*1.0; 
# K[m/s]=28.4329 m[MJ] P[yr]^-1/3 M^-2/3
m=K*np.sqrt(1-e*e)/28.4329*(P/365.25)**(1/3)*M**(2/3)*317.83; a=(M*(P/365.25)**2)**(1/3); q=lambda x:np.round(np.percentile(x,[2.5,16,50,84,97.5]),3)
for n,x in dict(P=P,e=e,K=K,msini=m,a=a).items(): print(n,q(x))
t=np.arange(61400,62500,4.); tm,tn,am=[],[],[]
for c in C[:2500]:
    y=hs.kepl(t,*c[:4])[:,0]*c[4]; s=(t>61400)&(t<61400+np.exp(c[0])); tm.append(t[s][y[s].argmax()]); tn.append(t[s][y[s].argmin()])
def circ(x,p=632): z=np.exp(2j*np.pi*np.array(x)/p).mean(); return np.angle(z)/2/np.pi*p
for n,x in (('fastest away',tm),('slowest',tn)):
    c0=circ(x); d=(np.array(x)-c0+316)%632-316; l=np.percentile(d,[16,50,84])+c0; l+=632*np.ceil((61420-l[1])/632); print(n,Time(l,format='mjd').iso, Time(l+632,format='mjd').iso[1])
# expected speeds on dates, relative to Feb 2027
d=['2027-02-15','2027-04-15','2027-06-15','2027-08-01','2028-02-15','2028-05-15','2028-08-01']; td=Time(d).mjd; Y=np.array([hs.kepl(td,*c[:4])[:,0]*c[4] for c in C[:3000]]); 
for i,x in enumerate(d): print(x,np.round(np.percentile(Y[:,i],[16,50,84]),1))
