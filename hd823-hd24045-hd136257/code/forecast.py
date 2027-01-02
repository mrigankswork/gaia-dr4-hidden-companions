# when will each orbit next do something that anyone can check? (from the final chains)
import numpy as np
D=2*np.pi; J0=2457936.875; yr=lambda t:2000+(t-2451545)/365.25
def kep(M,e):
    M=(M+np.pi)%D-np.pi; E=M+e*np.sin(M)
    for _ in range(25): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def orb(files,nc,k):
    c=np.concatenate([np.load('exo/out/j_%s.npz'%f)['c'] for f in files]); c=c[np.random.default_rng(1).integers(0,len(c),1500)]; q=c[:,7*k:7*k+7]; M=c[:,7*nc]; P=np.exp(q[:,0]); e=q[:,1]**2+q[:,2]**2; w=np.arctan2(q[:,1],q[:,2]); m=np.exp(q[:,4])/1047.5655; a=((P*86400)**2*1.32712440018e20*(M+m)/(4*np.pi**2))**(1/3)*m/(M+m); K=D*a*np.sqrt(1-q[:,5]**2)/(P*86400*np.sqrt(1-e*e)); return P,e,w,q[:,3]*P,K
def rv(o,t): P,e,w,T,K=[x[:,None] for x in o]; E=kep(D*(t[None]-J0-T)/P,e); cn=(np.cos(E)-e)/(1-e*np.cos(E)); sn=np.sqrt(1-e*e)*np.sin(E)/(1-e*np.cos(E)); return K*(np.cos(w)*cn-np.sin(w)*sn+e*np.cos(w))
s=lambda x:'%.2f (%.2f-%.2f)'%tuple(np.percentile(x,[50,2.5,97.5]))
for nm,f,nc,k,span in(('HD 823 b',['HD823_all_1','HD823_all_2'],1,0,(2027,2041)),('HD 24045 b',['HD24045_all_1','HD24045_all_2'],1,0,(2027,2031)),('HD 136257 b',['HD136257c_zpB_1','HD136257c_zpB_2'],2,0,(2027,2028.13)),('HD 136257 c',['HD136257c_zpB_1','HD136257c_zpB_2'],2,1,(2027,2046))):
    o=orb(f,nc,k); t=np.linspace(*[2451545+(y-2000)*365.25 for y in span],700); v=rv(o,t); print(nm,'lowest speed',s(yr(t[v.argmin(1)])),'| highest',s(yr(t[v.argmax(1)])),'| closest approach',s([yr(next(T+J0+n*P for n in range(-60,60) if T+J0+n*P>t[0])) for P,T in zip(o[0],o[3])]))
    for a,b in((2027.5,2028.5),(2028.5,2029.5),(2029.5,2030.5)) if nm=='HD 823 b' else []: x=rv(o,np.array([2451545+(q-2000)*365.25 for q in(a,b)])); print('   change %.1f to %.1f: %s m/s'%(a,b,s(x[:,1]-x[:,0])))
