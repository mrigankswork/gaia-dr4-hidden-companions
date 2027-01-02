# robustness of HD 136257's two companions, speeds only, batched chains
import sys; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); import numpy as np,pandas as pd; from rvmc import RV,T0; from joint2 import run,kepler,D
class R2(RV): # two orbits: [7.. per orbit]
    def __init__(s,d,Pin=(300,550),Pout=(1500,40000),zp=False): super().__init__(d); s.nd=10+s.nj; s.Pi,s.Po=Pin,Pout; s.zp=zp
    def one(s,q,t): return RV.curve(s,q,t)
    def curve(s,X,t): return RV.curve(s,X[:,:5],t)+RV.curve(s,X[:,5:10],t)
    def ll(s,X):
        r=s.v[None]-s.curve(X,s.t); s2=s.e[None]**2+np.exp(2*X[:,10:])[:,s.iu]; w=1/s2; H=np.einsum('ni,bn,nj->bij',s.B,w,s.B,optimize=True)+np.diag(1/s.S**2)[None]; b=np.einsum('ni,bn->bi',s.B,r*w); L=np.linalg.cholesky(H); z=np.linalg.solve(L,b[...,None])[...,0]; return -.5*((r*r*w).sum(1)-(z*z).sum(1)+np.log(s2).sum(1))-np.log(np.diagonal(L,axis1=1,axis2=2)).sum(1)-np.log(s.S).sum()
    def lp(s,X):
        ok=(X[:,0]>np.log(s.Pi[0]))&(X[:,0]<np.log(s.Pi[1]))&(X[:,5]>np.log(s.Po[0]))&(X[:,5]<np.log(s.Po[1]))&(X[:,10:]>np.log(.3)).all(1)&(X[:,10:]<np.log(60)).all(1); o=np.full(len(X),-np.inf)
        for k in(0,5): ok&=(X[:,k+1]**2+X[:,k+2]**2<.9)&(X[:,k+4]>np.log(.3))&(X[:,k+4]<np.log(1000))
        if ok.any(): Y=X[ok]; o[ok]=s.ll(Y)-.5*((Y[:,10:]-1.5)**2/1.5**2).sum(1)+2.09*np.log(1-Y[:,1]**2-Y[:,2]**2)+2.09*np.log(1-Y[:,6]**2-Y[:,7]**2)
        return o
    def wrap(s,X): X=X.copy(); X[:,3]%=1; X[:,8]%=1; return X
    def start(s,rng,n):
        o=[]
        for lo,hi in(s.Pi,s.Po): e=rng.beta(1,3,n); w=rng.uniform(0,D,n); o+=[rng.uniform(np.log(lo),np.log(hi),n),np.sqrt(e)*np.sin(w),np.sqrt(e)*np.cos(w),rng.random(n),rng.uniform(1,5,n)]
        return np.c_[np.array(o).T,rng.uniform(.3,2.5,(n,s.nj))]
if __name__=='__main__':
    k=sys.argv[1]; d=pd.read_csv('exo/out/HD136257c.csv'); m=d.ins.isin(['C14','C24'])
    Pin=(300,550)
    if k=='new': d=d[m]
    if k=='half1': d=d[m&(d.t<59500)]
    if k=='half2': d=d[m&(d.t>=59500)]
    if k=='wide': Pin=(50,1200)
    F=R2(d.reset_index(drop=True),Pin); c,l,a=run(F,1,nw=90,nopt=2000,nb=1500,ns=2500); q=lambda x:'%.4g (%.4g-%.4g)'%tuple(np.percentile(x,[50,2.5,97.5]))
    tp=((c[:,3]+0)*np.exp(c[:,0])) # time of periastron after T0
    print('%-6s n %d best %.1f inner P %s e %s K %s peri(T0+) %s | outer P %s e %s K %s | jit %s'%(k,len(d),l.max(),q(np.exp(c[:,0])),q(c[:,1]**2+c[:,2]**2),q(np.exp(c[:,4])),q(tp),q(np.exp(c[:,5])),q(c[:,6]**2+c[:,7]**2),q(np.exp(c[:,9])),dict(zip(F.U,np.exp(np.median(c[:,10:],0)).round(1)))))
    if k in('all','new'): Z=F.offs2(c) if hasattr(F,'offs2') else None; np.savez(f'exo/out/r2_{k}.npz',c=c[::10],l=l[::10])
    r=F.v-F.curve(c[[l.argmax()]],F.t)[0]; B=np.linalg.lstsq(F.B/np.sqrt(F.e**2+49)[:,None],r/np.sqrt(F.e**2+49),rcond=None)[0]; print('       zero points relative to C07:',{u:round(F.z0[i]+B[i]-(F.z0[F.U.index('C07')]+B[F.U.index('C07')]),1) for i,u in enumerate(F.U)} if 'C07' in F.U else '','rms',round(np.std(r-F.B@B),1))
