"""TESS 2-minute data of TOI-4103: every transit, own fit."""
import batman,numpy as np,pandas as pd; from scipy.optimize import least_squares
D=pd.concat([pd.read_csv(f'tess_{k}.csv') for k in (0,1,2)]).sort_values('t'); P0,T0=12.2740928,2459754.903759; e1,w1=.425,156.
n=np.round((D.t-T0)/P0); D['n']=n; D['dt']=D.t-T0-n*P0; W=D[abs(D.dt)<.35].copy(); O=[]
for k,g in W.groupby('n'):
    a=g[(abs(g.dt)>.1)]; i=g[abs(g.dt)<.07]
    if len(a)<200 or len(i)<60 or (a.dt<0).sum()<60 or (a.dt>0).sum()<60: continue
    c=np.polyfit(a.dt,a.f,1); r=a.f-np.polyval(c,a.dt); a=a[abs(r)<4*r.std()]; c=np.polyfit(a.dt,a.f,1); g=g.assign(y=g.f/np.polyval(c,g.dt),s=(a.f-np.polyval(c,a.dt)).std()); O.append(g[abs(g.y-1)<.05])
W=pd.concat(O); N=sorted(W.n.unique()); print('transits',len(N),[int(x) for x in N],'noise ppm',round(W.s.median()*1e6))
W['bin']=(W.dt*24*60/5).round(); B=W.groupby(['n','bin']).agg(dt=('dt','mean'),y=('y','mean'),s=('s','mean'),c=('y','size')).reset_index(); B['s']=B.s/np.sqrt(B.c)
def model(dt,k,b,ar,u,P=P0,e=e1,w=w1,t0=0.):
    p=batman.TransitParams(); p.t0=t0; p.per=P; p.rp=k; p.a=ar; ci=b/ar*(1+e*np.sin(np.radians(w)))/(1-e*e); p.inc=np.degrees(np.arccos(min(ci,.999))); p.ecc=e; p.w=w; p.limb_dark='quadratic'; p.u=[u,.25]; return batman.TransitModel(p,np.asarray(dt,float),supersample_factor=3,exp_time=300/86400).light_curve(p),p.inc
q=B.dt.values; aR0=.1067*215.03/1.05
def res(x,b=None): 
    k,bb,ar,u,t0=x; m,_=model(q,k,bb,ar,u,t0=t0); return np.r_[(B.y-m)/B.s,(ar-aR0)/(.06*aR0),(u-.33)/.1]
best=min((least_squares(res,[.11,b0,aR0,.33,0.],bounds=([.05,0,5,0,-.05],[.3,1.1,60,1,.05]),x_scale=[.01,.1,1,.1,.001]) for b0 in (.1,.5,.8)),key=lambda r:r.cost); C=np.linalg.inv(best.jac.T@best.jac); x=best.x; s=np.sqrt(np.diag(C)*max(1,2*best.cost/len(B))); m,inc=model(q,*x[:4],t0=x[4]); print('k %.4f±%.4f b %.2f±%.2f a/R %.1f±%.1f u %.2f t0 %.5f±%.5f d'%(x[0],s[0],x[1],s[1],x[2],s[2],x[3],x[4],s[4]),'inclination %.2f'%inc,'chi2/n %.2f'%(2*best.cost/len(B)),'flat chi2',round((((B.y-1)/B.s)**2).sum()),'model chi2',round(2*best.cost))
bs=[]; 
for b in np.arange(0,.95,.05):
    r=least_squares(lambda z:res([z[0],b,z[1],z[2],z[3]]),[x[0],x[2],x[3],x[4]]); bs.append((round(b,2),round(2*r.cost-2*best.cost,1),round(model([0.],r.x[0],b,r.x[1],r.x[2])[1],2)))
print('b scan (b, chi2 rise, inclination)',bs)
T=[]
for k,g in B.groupby('n'):
    f=lambda z:(g.y-z[1]*(model(g.dt,*x[:4],t0=z[0])[0]-1)-1)/g.s; r=least_squares(f,[x[4],1.],x_scale=[.001,.1]); c=np.sqrt(np.diag(np.linalg.inv(r.jac.T@r.jac))); T.append((int(k),T0+k*P0+r.x[0],c[0]*1440,r.x[1]*x[0]**2*1e6,c[1]*x[0]**2*1e6))
T=pd.DataFrame(T,columns='n t err_min depth_ppm derr'.split()); w=1/T.err_min**2; c,cv=np.polyfit(T.n,T.t,1,w=1/T.err_min,cov='unscaled'); T['oc_min']=(T.t-np.polyval(c,T.n))*1440; print(T.round(3).to_string(index=False)); print('P %.7f ± %.7f T0 %.5f'%(c[0],np.sqrt(cv[0,0])/1440,c[1]),'timing chi2 %.1f for %d'%(((T.oc_min/T.err_min)**2).sum(),len(T)-2)); 
od,ev=T[T.n%2!=0],T[T.n%2==0]; av=lambda z:(np.average(z.depth_ppm,weights=1/z.derr**2),(1/z.derr**2).sum()**-.5); print('odd',av(od),'even',av(ev)); T.to_csv('transits.csv',index=False); W.to_csv('tess_win.csv',index=False); np.save('tpar.npy',x)
Rs=1.05; print('radius %.2f R_Jup'%(x[0]*Rs*9.731),'= %.1f Earths'%(x[0]*Rs*109.1))
