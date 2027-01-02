import sys,hs; import numpy as np,pandas as pd; key=sys.argv[1]; Ps=[float(x) for x in sys.argv[2].split(',')]; src=open('gpper.py').read().split('z0s=[')[0]; exec(src)
z0s=[np.array([0.5,np.log(v.std()),np.log(20),p,-.6]) for p in (7,9.2,14)]; m=fit(tuple(Ps),z0s); z=m.x; print(key,'noise jit %.1f amp %.1f decay %.0f rot %.2f'%(*np.exp(z[:3]),z[3]))
L0=ch(z)
def amp(mask,y=None,K=L0@L0.T):
    i=np.where(mask)[0]; L=np.linalg.cholesky(K[np.ix_(i,i)]); w=lambda a:solve_triangular(L,a,lower=True); y=v if y is None else y; X=w(np.c_[y[i],*[np.c_[np.cos(TAU*(t[i]-57000)/p),np.sin(TAU*(t[i]-57000)/p)] for p in Ps]]); M=X[:,1:]; C=np.linalg.inv(M.T@M); th=C@(M.T@X[:,0]); out=[]
    for j in range(len(Ps)): a=th[2*j:2*j+2]; c=C[2*j:2*j+2,2*j:2*j+2]; k=np.hypot(*a); u=a/k; n_=np.array([-u[1],u[0]]); out.append('P %.1f: K %.1f+-%.1f phase %.2f+-%.2f'%(Ps[j],k,(u@c@u)**.5,np.arctan2(a[1],a[0])/TAU,(n_@c@n_)**.5/k/TAU))
    return ' | '.join(out),th
print('all   ',amp(t>0)[0]); md=np.median(t); print('half 1',amp(t<md)[0]); print('half 2',amp(t>=md)[0]); ths=amp(t>0)[1]; cur=np.c_[tuple(np.c_[np.cos(TAU*(t-57000)/p),np.sin(TAU*(t-57000)/p)] for p in Ps)]@ths
for c in hs.C:
    u=o[c].values.astype(float)
    if np.isfinite(u).sum()<40: print(c,'none'); continue
    u=np.where(np.isfinite(u),u,np.nanmedian(u)); g=pd.Series(u).groupby(o.ins.values); u=(u-g.transform('median')).values; u=u/max(u.std(),1e-9); z_=np.clip(u,-4,4); A=np.c_[B]; r=z_-A@np.linalg.lstsq(A,z_,rcond=None)[0]; f2=np.arange(1/1500,1/2,1/np.ptp(t)/5)
    def pw(r): cc,ss=np.cos(TAU*t[:,None]*f2),np.sin(TAU*t[:,None]*f2); a_,b_,x=(cc*cc).sum(0),(ss*ss).sum(0),(cc*ss).sum(0); e,g=cc.T@r,ss.T@r; q=(e*e*b_-2*e*g*x+g*g*a_)/(a_*b_-x*x); return len(t)/2*np.log((r@r)/(r@r-q))
    pg=pw(r); rng=np.random.default_rng(0); sh=[pw(rng.permutation(r)).max() for _ in range(40)]; print('%-9s best P %.2f gain %.1f (shuffles %.1f); near signal(s) %s; r with curve %.2f, r with speeds %.2f'%(c,1/f2[pg.argmax()],pg.max(),max(sh),' '.join('%.1f'%pg[abs(np.log(1/f2/p))<.08].max() for p in Ps),np.corrcoef(r,cur)[0,1],np.corrcoef(r,v)[0,1]))
