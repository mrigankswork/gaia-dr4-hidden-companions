import sys; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); from pred823 import *; from scipy.optimize import minimize
def nightly(t,v,e):
    k=np.floor(t-.2); o=[]
    for x in np.unique(k): m=k==x; w=1/e[m]**2; o.append(((t[m]*w).sum()/w.sum(),(v[m]*w).sum()/w.sum(),w.sum()**-.5))
    return np.array(o).T
h=pd.read_csv('../hunt4/htar_HD823.csv'); n=pd.read_csv('exo/rv/NIRPS_2319816363189763456.csv').dropna(subset=['rv'])
for nm,t,v,e in(('HARPS',h.t.values+.5,h.rv.values*1e3,h.erv.values*1e3),('NIRPS',n.mjd.values+.5,n.rv.values*1e3,n.e.values*1e3)):
    t,v,e=nightly(t,v,e); A=np.c_[np.ones(len(t)),(t-t.mean())/365.25]
    def nll(p,X): s2=e**2+np.exp(2*p[0]); w=1/s2; G=X.T@(X*w[:,None]); b=np.linalg.solve(G,X.T@(v*w)); r=v-X@b; return .5*((r*r*w).sum()+np.log(s2).sum())+.5*np.log(np.linalg.det(G)),b,G
    for it in range(2):
        lj=minimize(lambda p:nll(p,A)[0],[1.],method='Nelder-Mead').x; _,b,G=nll(lj,A); r=v-A@b; k=abs(r)<5*max(1.4826*np.median(abs(r)),1)
        if k.all() or it: break
        print(nm,'clipped',(~k).sum(),r[~k].round(0)); t,v,e,A=t[k],v[k],e[k],A[k]
    sb=np.sqrt(np.linalg.inv(G)[1,1]); y,sl=show(c,t,nm+' predicted'); print('   nights %d measured slope %.2f +- %.2f m/s/yr, scatter about line %.1f, jitter %.1f'%(len(t),b[1],sb,np.std(v-A@b),np.exp(lj[0])))
    jg=np.log(np.geomspace(.3,40,40)); u=v-np.median(v)
    def lz(Y): # marginal over zero point (flat) and jitter (log flat)
        o=[]
        for j in jg: w=1/(e**2+np.exp(2*j)); R=u[None]-Y; m=(R*w).sum(1)/w.sum(); o.append(-.5*(((R-m[:,None])**2*w).sum(1)-np.log(w).sum())-.5*np.log(w.sum()))
        o=np.array(o); M=o.max(); return M+np.log(np.exp(o-M).mean())
    print('   ln odds orbit vs no change %.1f ; orbit vs free straight line (slope prior N(0,10)) %.1f'%(lz(y)-lz(np.zeros((1,len(t)))),lz(y)-lz(np.random.default_rng(1).normal(0,10,(4000,1))*A[:,1][None])))
    lo,hi=np.percentile(sl,[2.5,97.5]); print('   rule 1:',lo-2*sb<b[1]<hi+2*sb,'| undecided?',abs(np.median(sl))<2*sb)
    pd.DataFrame(dict(t=t,v=v,s=e)).to_csv(f'exo/out/HD823_{nm}.csv',index=False)
