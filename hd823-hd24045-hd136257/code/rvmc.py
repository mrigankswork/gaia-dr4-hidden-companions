"""one-planet fit to velocities only (zero points marginalised, jitter per set), batched differential-evolution chains. usage: rvmc.py star sets(comma) seed"""
import sys; sys.path.insert(0,'.'); import numpy as np,pandas as pd; from joint2 import kepler,D,run
T0=58000.
class RV:
    def __init__(s,d,drift=False,Pmax=30000.):
        s.t,s.v,s.e=d.t.values-T0,d.v.values.astype(float),d.s.values; s.U=sorted(d.ins.unique()); s.iu=np.array([s.U.index(x) for x in d.ins]); s.z0=np.array([np.median(s.v[s.iu==i]) for i in range(len(s.U))]); s.v=s.v-s.z0[s.iu]; s.B=(s.iu[:,None]==np.arange(len(s.U))).astype(float)
        if drift: s.B=np.c_[s.B,s.t/3652.5]
        s.S=np.r_[np.full(len(s.U),1000.),[300.]*drift]; s.nj=len(s.U); s.nd=5+s.nj; s.Pmax=Pmax; s.nc=1
    def curve(s,X,t):
        P=np.exp(X[:,0])[:,None]; e=(X[:,1]**2+X[:,2]**2)[:,None]; w=np.arctan2(X[:,1],X[:,2])[:,None]; E=kepler(D*(t[None]/P-X[:,3][:,None]),e); cn=(np.cos(E)-e)/(1-e*np.cos(E)); sn=np.sqrt(1-e*e)*np.sin(E)/(1-e*np.cos(E)); return np.exp(X[:,4])[:,None]*(np.cos(w)*cn-np.sin(w)*sn+e*np.cos(w))
    def ll(s,X):
        r=s.v[None]-s.curve(X,s.t); s2=s.e[None]**2+np.exp(2*X[:,5:])[:,s.iu]; w=1/s2; H=np.einsum('ni,bn,nj->bij',s.B,w,s.B,optimize=True)+np.diag(1/s.S**2)[None]; b=np.einsum('ni,bn->bi',s.B,r*w); L=np.linalg.cholesky(H); z=np.linalg.solve(L,b[...,None])[...,0]; return -.5*((r*r*w).sum(1)-(z*z).sum(1)+np.log(s2).sum(1))-np.log(np.diagonal(L,axis1=1,axis2=2)).sum(1)-np.log(s.S).sum()
    def lp(s,X):
        ok=(X[:,0]>np.log(100))&(X[:,0]<np.log(s.Pmax))&(X[:,1]**2+X[:,2]**2<.9)&(X[:,4]>np.log(.3))&(X[:,4]<np.log(1000))&(X[:,5:]>np.log(.3)).all(1)&(X[:,5:]<np.log(60)).all(1); o=np.full(len(X),-np.inf)
        if ok.any(): Y=X[ok]; e=np.sqrt(Y[:,1]**2+Y[:,2]**2)**2; o[ok]=s.ll(Y)-.5*((Y[:,5:]-1.5)**2/1.5**2).sum(1)+2.09*np.log(np.clip(1-e,1e-9,1)) # beta(0.867,3.03)-like eccentricity prior (Kipping 2013), flat part dropped
        return o
    def wrap(s,X): X=X.copy(); X[:,3]%=1; return X
    def start(s,rng,n): e=rng.beta(1,3,n); w=rng.uniform(0,D,n); return np.c_[rng.uniform(np.log(300),np.log(s.Pmax*.7),n),np.sqrt(e)*np.sin(w),np.sqrt(e)*np.cos(w),rng.random(n),rng.uniform(0,5,n),rng.uniform(.3,2.5,(n,s.nj))]
    def offs(s,X): # zero points (posterior mean) per draw
        r=s.v[None]-s.curve(X,s.t); w=1/(s.e[None]**2+np.exp(2*X[:,5:])[:,s.iu]); H=np.einsum('ni,bn,nj->bij',s.B,w,s.B,optimize=True)+np.diag(1/s.S**2)[None]; b=np.einsum('ni,bn->bi',s.B,r*w); z=np.linalg.solve(H,b[...,None])[...,0]; z[:,:s.nj]+=s.z0; return z
q=lambda x:'%.4g +%.2g -%.2g (95%% %.4g-%.4g)'%(np.median(x),np.percentile(x,84.1)-np.median(x),np.median(x)-np.percentile(x,15.9),*np.percentile(x,[2.5,97.5]))
def rep(F,c,l): print('best %.1f | P'%l.max(),q(np.exp(c[:,0])),'| e',q(c[:,1]**2+c[:,2]**2),'| K',q(np.exp(c[:,4])),'| jit',dict(zip(F.U,np.exp(np.median(c[:,5:],0)).round(1))))
if __name__=='__main__':
    d=pd.read_csv(f'exo/out/{sys.argv[1]}.csv'); S=sys.argv[2].split(','); d=d[d.ins.isin(S)] if S!=['all'] else d; F=RV(d); c,l,a=run(F,int(sys.argv[3]),nw=80,nopt=1500,nb=1500,ns=3000); rep(F,c,l); np.savez(f'exo/out/rvmc_{sys.argv[1]}_{sys.argv[2]}_{sys.argv[3]}.npz',c=c,l=l)
