"""Measure the 2019-2020 transit times (30-minute data) with the fixed shape."""
import batman,numpy as np,pandas as pd; from scipy.optimize import least_squares
D=pd.concat([pd.read_csv(f'ffi_{k}.csv') for k in (0,1,2)]).sort_values('t'); x=np.load('tpar.npy'); P0,T0=12.2740928,2459754.903759; e1,w1=.425,156.; Q=pd.read_csv('ttv_prediction.csv').set_index('n'); O=[]
def model(t,t0,ex):
    p=batman.TransitParams(); p.t0=t0; p.per=P0; p.rp=x[0]; p.a=x[2]; ci=x[1]/x[2]*(1+e1*np.sin(np.radians(w1)))/(1-e1*e1); p.inc=np.degrees(np.arccos(ci)); p.ecc=e1; p.w=w1; p.limb_dark='quadratic'; p.u=[x[3],.25]; return batman.TransitModel(p,np.asarray(t,float),supersample_factor=15,exp_time=ex).light_curve(p)
for n in Q.index:
    tc=Q.t_line[n]; g=D[abs(D.t-tc)<.45]; i=abs(g.t-tc)<.075; l=(g.t-tc<-.1).sum(); r=(g.t-tc>.1).sum()
    if i.sum()<4 or l<6 or r<6: continue
    a=g[~i&(abs(g.t-tc)>.1)]; c=np.polyfit(a.t-tc,a.f,2); q=a.f-np.polyval(c,a.t-tc); a=a[abs(q)<4*q.std()]; s=(a.f-np.polyval(np.polyfit(a.t-tc,a.f,2),a.t-tc)).std()
    f=lambda z:(g.f.values/(z[2]+z[3]*(g.t.values-tc)+z[4]*(g.t.values-tc)**2)-1-z[1]*(model(g.t.values-tc,z[0],1800/86400)-1))/s
    b=min((least_squares(f,[s0,1.,1.,0.,0.],x_scale=[.001,.1,.001,.01,.01]) for s0 in (-.004,0.,.004)),key=lambda r:r.cost); ce=np.sqrt(np.diag(np.linalg.inv(b.jac.T@b.jac)))*max(1,np.sqrt(2*b.cost/(len(g)-5))); O.append((n,tc+b.x[0],b.x[0]*1440,ce[0]*1440,b.x[1]*x[0]**2*1e6,ce[1]*x[0]**2*1e6,2*b.cost/(len(g)-5),i.sum()))
O=pd.DataFrame(O,columns='n t shift err depth derr chi2r nin'.split()); O['pred']=O.n.map(Q.shift_min); O['epred']=O.n.map(Q.shift_err); O['eline']=O.n.map(Q.err_line_min); O.to_csv('transits_2019.csv',index=False); print(O.round(2).to_string(index=False))
d=O['shift'].values; m=O.pred.values
# errors of the straight line are common to all transits: put them in the covariance (amplitude at the mean epoch)
C=np.diag(O.err**2)+np.outer(O.eline,O.eline); Ci=np.linalg.inv(C); Cp=C+np.outer(O.epred,O.epred); c0=d@Ci@d; c1=(d-m)@np.linalg.inv(Cp)@(d-m); print('straight line chi2 %.1f, joint orbit chi2 %.1f for %d transits; difference %.1f'%(c0,c1,len(O),c0-c1)); w=1/O.err**2; print('mean shift seen %.2f ± %.2f (line error %.2f), predicted %.2f'%(np.average(d,weights=w),w.sum()**-.5,O.eline.mean(),np.average(m,weights=w)))
