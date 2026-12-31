"""Final orbit with the dip times added, then the companion's mass and size."""
import sys; sys.path.insert(0,sys.argv[1]); from orb import *; from orbit import companion_mass
KP=np.concatenate([np.load(f"{sys.argv[1]}/tr_0011_0038_0065_0103_{i}.npy").reshape(-1,9) for i in(1,2,3,4)]); ch=[np.load(f"{sys.argv[1]}/tr_0011_0038_0065_0103_{i}.npy") for i in(1,2,3,4)]; m=np.array([c.reshape(-1,9).mean(0) for c in ch]); s_=np.array([c.reshape(-1,9).std(0) for c in ch]); print('chain agreement (spread of means / sd):',np.round(m.std(0)/s_.mean(0),2)[:5])
P0,sP,Tc0,sT=KP[:,0].mean(),KP[:,0].std(),KP[:,1].mean()+2457000,KP[:,1].std(); print('period from dips %.5f +- %.5f'%(P0,sP))
def tp(P,Tc,e,w): f=np.pi/2-w; E=2*np.arctan2(np.sqrt(1-e)*np.sin(f/2),np.sqrt(1+e)*np.cos(f/2)); return Tc-P*(E-e*np.sin(E))/2/np.pi
def res(p,J=.01,hx=slice(None)):
    P,Tc,e,w,K,g,dg=p; Tp=tp(P,Tc,e,w); return np.r_[((v-g-K*rv(t,P,Tp,e,w))/np.hypot(s,J))[hx],(gv-g-dg-K*rv(gt,P,Tp,e,w))/gs,dg/.3,(P-P0)/sP,(Tc-Tc0)/sT]
r=least_squares(res,[P0,Tc0,.56,np.radians(198.5),6.11,12.712,0],x_scale=[1e-4,.002,.001,.01,.01,.01,.1]); C=np.linalg.inv(r.jac.T@r.jac); x=r.x; q=res(x); print('chi2 HARPS %.1f/16 Gaia %.1f/%d'%((q[:16]**2).sum(),(q[16:16+len(gt)]**2).sum(),len(gt)))
for n,a,b in zip('P Tc e w K g dg'.split(),x,np.sqrt(np.diag(C))): print(n,'%.5f +- %.5f'%((np.degrees(a),np.degrees(b)) if n=='w' else (a,b)))
rr=v-x[5]-x[4]*rv(t,x[0],tp(*x[:4]),x[2],x[3]); print('HARPS residual rms, 15 best spectra %.1f m/s'%(1000*rr[s<.05].std()),'all',np.round(rr*1000,0))
rng=np.random.default_rng(5); N=40000; D=rng.multivariate_normal(x,C,N); i=rng.integers(len(KP),size=N); k,b,aR=KP[i,2],KP[i,3],np.exp(KP[i,4])
f=lambda z,n=3:f'%.{n}f (68%%: %.{n}f to %.{n}f)'%tuple(np.percentile(z,[50,15.9,84.1]))
for nm,M,R in(('Gaia DR3 FLAME, error widened',rng.normal(1.20,.10,N),rng.normal(2.09,.08,N)),('TESS input catalogue',rng.normal(1.09,.146,N),rng.normal(2.06,.11,N))):
    M=M.clip(.5); m2=companion_mass(D[:,0],D[:,4],M,D[:,2]); a=((M+m2)*(D[:,0]/365.25)**2)**(1/3)*215.03; inc=np.arccos(np.clip(b/(aR*(1-D[:,2]**2)/(1+D[:,2]*np.sin(D[:,3]))),0,1)); m2=m2/np.sin(inc); print(nm,'| companion Suns',f(m2,4),'Jupiters',f(m2*1047.57,1),'| below 0.080 Suns',round((m2<.08).mean(),2),'below 0.075',round((m2<.075).mean(),2),'| radius RJ',f(k*R*9.731,2),'Rsun',f(k*R,4),'| a/R from masses',f(a/R,1),'from dips',f(aR,1),'| inc',f(np.degrees(inc),2))
rh=aR**3*3*np.pi/(6.674e-8*(x[0]*86400)**2)/1.4098; print('star density from dips (Suns)',f(rh,3),'FLAME',round(1.2/2.09**3,3))
g2=2*np.pi/(D[:,0]*86400)*np.sqrt(1-D[:,2]**2)*D[:,4]*1e5/((k/aR)**2); print('companion log g (no star model needed)',f(np.log10(g2),2))
hx=np.arange(16)!=5
# score of the listed period: best orbit with P=22.3095
b=(1e9,)
for e in np.arange(0,.95,.05):
    for w in np.radians(np.arange(0,360,10)):
        for Tc in np.arange(0,22.3095,.4): c,rs=solve(22.3095,2460090+Tc,e,w); b=min(b,(rs.std(),e,np.degrees(w)))
print('best possible orbit at the listed 22.3095 d leaves residuals of %.2f km/s'%b[0])
np.savez(sys.argv[1]+'/final.npz',x=x,C=C)
