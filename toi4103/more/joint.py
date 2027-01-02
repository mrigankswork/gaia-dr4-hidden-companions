"""Joint fit of the Gaia DR4 orbit (values + correlations) and the NEID speeds. usage: joint.py seed mode   mode: joint | rvonly | gaiaonly"""
from lib import *; import sys
seed,mode=int(sys.argv[1]),sys.argv[2]; rng=np.random.default_rng(seed); g=G0.iloc[0]
c=np.array([float(x) for x in g.correlations.strip('()').split(',')]); M=np.eye(12); k=0
for j in range(1,12):
    for i in range(j): M[i,j]=M[j,i]=c[k]; k+=1
ix=[2,5,6,7,8,9,10,11]; nm=['parallax','semi_major_axis','arg_periastron','pos_ascending_node','inclination','eccentricity','period','t_periastron']
mu=np.array([g[x] for x in nm]); sd=np.array([g[x+'_error'] for x in nm]); S=M[np.ix_(ix,ix)]*np.outer(sd,sd); Si=np.linalg.inv(S); MS,eMS=1.01,.09
def rv_(T,P,Tp,e,w):
    A=2*np.pi*(T[None]-Tp[:,None])/P[:,None]; A=np.mod(A+np.pi,2*np.pi)-np.pi; e_=e[:,None]; E=A+e_*np.sin(A)
    for _ in range(40): E=E-(E-e_*np.sin(E)-A)/(1-e_*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e_)*np.sin(E/2),np.sqrt(1-e_)*np.cos(E/2)); return np.cos(nu+w[:,None])+e_*np.cos(w)[:,None]
def lp(X):
    """X: plx a w W i e P Tp | K1 h k gam lnj"""
    n=len(X); L=np.zeros(n); p,a,w,_,inc,e,P,Tp=X[:,:8].T; K1,h,kk,gam,lj=X[:,8:13].T; e1=h*h+kk*kk; ok=(a>0)&(e>=0)&(e<.95)&(e1<.9)&(K1>0)&(P>100)&(inc>0)&(inc<180)&(lj>-1)&(lj<6)&(p>1)&(P<20000)&(abs(Tp-mu[7])<(1e9 if mode!='rvonly' else P/2+1))
    X=np.where(ok[:,None],X,np.r_[mu,200,.3,.3,0,2]); p,a,w,_,inc,e,P,Tp=X[:,:8].T; K1,h,kk,gam,lj=X[:,8:13].T; e1=h*h+kk*kk; w1=np.arctan2(kk,h)
    if mode!='rvonly': d=X[:,:8]-mu; L-=.5*np.einsum('ij,jk,ik->i',d,Si,d)
    else: L-=.5*((p-mu[0])/sd[0])**2+np.log(P)+np.log(a)+.5*((inc-90)/40)**2
    if mode!='gaiaonly':
        nu=np.pi/2-w1; E=2*np.arctan(np.sqrt((1-e1)/(1+e1))*np.tan(nu/2)); tp=T1-P1/(2*np.pi)*(E-e1*np.sin(E)); K=Kout(a,p,P,e,inc)
        m=gam[:,None]+K1[:,None]*rv_(t,np.full(n,P1),tp,e1,w1)+K[:,None]*rv_(t,P,REF+Tp,e,np.radians(w)); q=s[None]**2+np.exp(2*lj)[:,None]; L+=(-.5*(v-m)**2/q-.5*np.log(q)).sum(1)
    L-=.5*(e1/.5)**2; return np.where(ok,L,-1e300)
nw=120; X=np.c_[rng.multivariate_normal(mu,S,nw),rng.normal(215,20,nw),rng.normal(-.5,.15,nw),rng.normal(.2,.15,nw),rng.normal(0,80,nw),rng.normal(3,.3,nw)]; X[:,5]=np.clip(X[:,5],.05,.9); X[:,1]=abs(X[:,1]); L=lp(X); keep=[]; N=9000
for it in range(N):
    for h_ in (0,1):
        A=np.arange(h_,nw,2); B=np.arange(1-h_,nw,2); i,j=rng.choice(B,len(A)),rng.choice(B,len(A)); gg=1. if it%10==0 else 2.38/np.sqrt(26)*rng.choice([1,.5,.2])
        Y=X[A]+gg*(X[i]-X[j])+rng.normal(0,1e-5,(len(A),13))*np.r_[sd,10,.1,.1,10,.1]; l=lp(Y); u=np.log(rng.random(len(A)))<l-L[A]; X[A[u]]=Y[u]; L[A[u]]=l[u]
    if it>N*.4 and it%20==0: keep.append(np.c_[X.copy(),L])
Z=np.concatenate(keep); import os; np.save(f"post_{mode}_{seed}{'_all' if os.environ.get('KEEPFLAG')=='1' else ''}.npy",Z)
def msol(K,P,e,i,M):
    f=K**3*(P*86400)*(1-e*e)**1.5/(2*np.pi*6.674e-11)/1.989e30/np.sin(np.radians(i))**3; m=(f*M*M)**(1/3)
    for _ in range(50): m=(f*(M+m)**2)**(1/3)
    return m*1047.57
Z=Z[Z[:,-1]>-1e200]; p,a,w,W,inc,e,P,Tp=Z[:,:8].T; K=Kout(a,p,P,e,inc); Ms=rng.normal(MS,eMS,len(Z)); m=msol(K,P,e,inc,Ms); e1=Z[:,9]**2+Z[:,10]**2; m1=Z[:,8]*np.sqrt(1-e1**2)*(P1*86400/(2*np.pi*6.674e-11))**(1/3)*(Ms*1.989e30)**(2/3)/1.898e27
f=lambda x:'%.3g (%.3g to %.3g)'%tuple(np.percentile(x,[50,16,84]))
print(mode,seed,'best',round(Z[:,-1].max(),1),'| M_out',f(m),'K_out',f(K),'P',f(P),'e',f(e),'i',f(inc),'Tp',f(Tp),'w',f(w),'| K1',f(Z[:,8]),'e1',f(e1),'w1',f(np.degrees(np.arctan2(Z[:,10],Z[:,9]))%360),'m1',f(m1),'jit',f(np.exp(Z[:,12])),'P(m>13)',round((m>13).mean(),2))
