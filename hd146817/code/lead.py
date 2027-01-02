"""one census star: nightly speeds, Kepler fit with bootstrap, forecast for given dates. usage: lead.py STAR P0 M1 [nboot]; writes exo/leads/STAR.npz"""
import sys,glob,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); from scipy.optimize import least_squares; TAU=2*np.pi
import importlib.util; sp=importlib.util.spec_from_file_location('cs','exo/census.search.py'); sys.argv,av=[sys.argv[0]],sys.argv; cs=importlib.util.module_from_spec(sp); sp.loader.exec_module(cs); sys.argv=av
def kep(t,P,a,b,ph):
    e=min(a*a+b*b,.9); w=np.arctan2(b,a); M=TAU*(((t-57000)/P-ph)%1); E=M+e*np.sin(M)
    for _ in range(40): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.cos(f+w)+e*np.cos(w)
class S:
    def __init__(s,o,trend=True,zs=20.):
        s.o=o; s.t=o.t.values; s.v=o.v.values; s.G=sorted(o.ins.unique()); B=[np.ones(len(o))]+[(o.ins==g)*1. for g in s.G]; s.pr=[1e5]+[zs if g[0]=='C' else 1e4 for g in s.G]
        if trend: B.append((s.t-57000)/3652.5); s.pr.append(1e4)
        s.B=np.array(B).T; s.pr=np.array(s.pr); s.sg=np.hypot(o.s.values,5.)
    def lin(s,X,v=None,sg=None):
        v=s.v if v is None else v; sg=s.sg if sg is None else sg; A=np.c_[X,s.B] if X is not None else s.B; p=np.r_[np.full(A.shape[1]-len(s.pr),1e4),s.pr]; Q=np.vstack([A/sg[:,None],np.diag(1/p)]); y=np.r_[v/sg,np.zeros(len(p))]; b=np.linalg.lstsq(Q,y,rcond=None)[0]; return b,y-Q@b,v-A@b
    def fit(s,Ps,n=16,v=None,wd=.12,seed=0,x0=None):
        r=np.random.default_rng(seed); best=None; k=len(Ps); lo=np.concatenate([[np.log(P)-wd,-.94,-.94,-2] for P in Ps]); hi=np.concatenate([[np.log(P)+wd,.94,.94,3] for P in Ps]); X=lambda p:np.array([kep(s.t,np.exp(p[4*i]),*p[4*i+1:4*i+4]) for i in range(k)]).T
        for i in range(n):
            p0=x0 if (x0 is not None and i==0) else np.concatenate([[np.log(P)+r.uniform(-wd,wd)*.5,*r.normal(0,.3,2),r.uniform()] for P in Ps]); q=least_squares(lambda p:s.lin(X(p),v)[1],np.clip(p0,lo+1e-4,hi-1e-4),bounds=(lo,hi),max_nfev=60)
            if best is None or q.cost<best.cost: best=q
        return best,X(best.x)
    def jit(s,r):
        for g in s.G: m=(s.o.ins==g).values; s.sg[m]=np.hypot(s.o.s.values[m],np.sqrt(max(np.var(r[m])*m.sum()/max(m.sum()-2,1)-np.mean(s.o.s.values[m]**2),1.)))
def msini(P,e,K,M): return K/28.4329*np.sqrt(1-e*e)*(P/365.25)**(1/3)*M**(2/3)
def load(nm): R=cs.R; return cs.prep(R[R.nm==nm])
if __name__=='__main__':
    nm,P0,M=sys.argv[1],[float(x) for x in sys.argv[2].split(',')],float(sys.argv[3]); NB=int(sys.argv[4]) if len(sys.argv)>4 else 100; o=load(nm); s=S(o); 
    for _ in range(3): q,X=s.fit(P0); b,_,r=s.lin(X); s.jit(r)
    q,X=s.fit(P0); b,_,r=s.lin(X); c0=(s.lin(None)[1]**2).sum(); rng=np.random.default_rng(3); print(nm,len(o),'nights',o.ins.value_counts().to_dict(),'chi2 without %.1f with %.1f, rms %.2f'%(c0,2*q.cost,r.std()),'jitter',{g:round(float(np.median(s.sg[o.ins==g])),1) for g in s.G}); k=len(P0); out=[]
    for j in range(NB):
        v=s.v-r+rng.normal(size=len(r))*s.sg; q2,X2=s.fit(P0,n=2,v=v,x0=q.x,seed=j); b2=s.lin(X2,v)[0]; out.append(np.r_[q2.x,b2])
    out=np.array(out); 
    for i in range(k):
        f=lambda z:np.array([np.exp(z[4*i]),z[4*i+1]**2+z[4*i+2]**2,abs(z[4*k+i]),msini(np.exp(z[4*i]),min(z[4*i+1]**2+z[4*i+2]**2,.9),abs(z[4*k+i]),M)]); c=f(np.r_[q.x,b]); S_=np.array([f(z) for z in out]); print('  P %.2f +- %.2f d, e %.2f +- %.2f, K %.2f +- %.2f m/s, M sin i %.3f +- %.3f MJ, a %.2f AU'%(c[0],S_[:,0].std(),c[1],S_[:,1].std(),c[2],S_[:,2].std(),c[3],S_[:,3].std(),(M*(c[0]/365.25)**2)**(1/3)))
    print('  trend %.2f +- %.2f m/s per decade; offsets'%(b[-1],out[:,-1].std()),dict(zip(s.G,b[k+1:k+1+len(s.G)].round(1)))); np.savez(f'exo/leads/{nm}.npz',x=q.x,b=b,out=out,k=k)
