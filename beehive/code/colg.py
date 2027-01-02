import sys,warnings; warnings.filterwarnings('ignore'); import numpy as np,pandas as pd; from scipy.linalg import solve_triangular; from scipy.optimize import minimize; TAU=2*np.pi
n,Ps,rot=sys.argv[1],[float(x) for x in sys.argv[2].split(',')],float(sys.argv[3]); d=np.load(f'col_{n}.pkl.npz',allow_pickle=True); S,bjd,mask=d['S'],d['bjd']-2400000,d['mask']; ok=np.isfinite(bjd); S,bjd,mask=S[ok],bjd[ok],mask[ok]; grp=np.where(np.char.startswith(mask.astype(str),'G'),'G','K')
for g in np.unique(grp): S[grp==g]-=np.nanmedian(S[grp==g],0)
sd=1.4826*np.nanmedian(abs(S-np.nanmedian(S,1)[:,None]),0); no=S.shape[1]; bands={'blue':range(8,31),'green':range(31,49),'red':range(49,no),'all':range(8,no)}; nt=np.floor(bjd+.0).astype(int)
def nightly(o):
    o=np.array(o); W=1/sd[o]**2; X=S[:,o]; m=np.nanmedian(X,1)[:,None]; bad=abs(X-m)>4*sd[o]; X=np.where(bad,np.nan,X); w=np.where(np.isfinite(X),W,0); y=np.nansum(np.nan_to_num(X)*w,1)/w.sum(1); e=1/np.sqrt(w.sum(1)); r=[]
    for q in np.unique(nt):
        for g in np.unique(grp[nt==q]): i=(nt==q)&(grp==g); r.append((bjd[i].mean(),y[i].mean(),e[i].mean()/i.sum()**.5,g))
    return pd.DataFrame(r,columns=['t','v','s','g'])
res={}
for b,o in bands.items():
    q=nightly(o); q=q[np.isfinite(q.v)&np.isfinite(q.s)]; md=q.groupby('g').v.transform('median'); q=q[abs(q.v-md)<6*1.4826*abs(q.v-md).median()]; t,v,s=q.t.values,q.v.values,q.s.values; B=np.array([(q.g==g)*1. for g in sorted(set(q.g))]).T; D=t[:,None]-t[None]
    def nl(z,ret=False):
        if not(-2<z[0]<4 and 0<z[1]<5 and 1.5<z[2]<5.5 and abs(z[3]-rot)<1.5 and -1.5<z[4]<1.5): return 1e9
        K=np.exp(2*z[1]-D**2/2/np.exp(2*z[2])-np.sin(np.pi*D/z[3])**2/2/np.exp(2*z[4]))+B@B.T*1e6; K[np.diag_indices(len(t))]+=s**2+np.exp(2*z[0])
        try: L=np.linalg.cholesky(K)
        except Exception: return 1e9
        X=solve_triangular(L,np.c_[v,*[np.c_[np.cos(TAU*(t-57000)/p),np.sin(TAU*(t-57000)/p)] for p in Ps]],lower=True); r,M=X[:,0],X[:,1:]; C=np.linalg.inv(M.T@M); th=C@(M.T@r)
        return (th,C) if ret else .5*r@r-.5*th@(M.T@r)+np.log(np.diag(L)).sum()
    m=minimize(nl,[1,2.5,2.8,rot,-.5],method='Nelder-Mead',options=dict(maxiter=600,adaptive=True)); th,C=nl(m.x,True); out=[]
    for j in range(len(Ps)): a=th[2*j:2*j+2]; c=C[2*j:2*j+2,2*j:2*j+2]; k=np.hypot(*a); u=a/k; p_=np.array([-u[1],u[0]]); out.append('P %.1f K %.1f +- %.1f phase %.2f +- %.2f'%(Ps[j],k,(u@c@u)**.5,np.arctan2(a[1],a[0])/TAU,(p_@c@p_)**.5/k/TAU))
    res[b]=(th,C); print(n,b,len(q),'err %.1f spot noise %.1f |'%(np.median(s),np.exp(m.x[1])),' | '.join(out)); 
    if b=='all': q.to_csv(f'colspeeds_{n}.csv',index=False)
