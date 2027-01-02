"""TOI-4103: own fit of the raw Gaia positions. usage (from gplan/): raw.py ast|both|rv seed Pstart"""
import sys; sys.path.insert(0,'.'); import numpy as np,pandas as pd,time,os
use,seed,Pg=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]); t0=time.time()
d=pd.read_csv('../north/t4103/neid.csv').sort_values('ccfjdsum'); d=d[d.flagged==0]
o=pd.DataFrame(dict(t=d.ccfjdsum,v=d.ccfrvmod*1e3,e=d.dvrms*1e3,g='NEID')); f='rv/clean_TOI4103.csv'
if not os.path.exists(f): o.to_csv(f,index=False)
import joint as J
def rvk(t,P,Tp,e,w):
    M=(2*np.pi*(t-Tp)/P)%(2*np.pi); nu=J.kep(M,np.array(e)); return np.cos(nu+w)+e*np.cos(w)
e1,w1=.425,np.radians(156); P1,T1=12.2740928,2459754.903759; nu=np.pi/2-w1; E=2*np.arctan(np.sqrt((1-e1)/(1+e1))*np.tan(nu/2)); tp=T1-P1/(2*np.pi)*(E-e1*np.sin(E))
F=J.Fit('TOI4103','2301721322374723072',1.01,.09,use,1); F.Bv[:,-1]=rvk(F.t,P1,tp,e1,w1)
print(use,seed,'visits',F.good.sum(),'of',len(F.y),'parallax %.3f'%F.plx,'5-par rms %.3f mas, median err %.3f'%(F.y0[F.good].std(),np.median(F.ea)),'null lnL %.2f'%F.null(),flush=True)
c,l,S=J.run(F,Pg,dP=.3,nw=60,nb=900,ns=1100,seed=seed); J.report(F,c,l,use); print('best lnL %.2f'%l.max(),'sec %.0f acc %.2f spread %.2f'%(time.time()-t0,*S)); w=np.degrees(np.arctan2(c[:,1],c[:,2]))%360; print('w',np.percentile(w,[16,50,84]).round(1),'node',np.percentile(np.degrees(c[:,6]),[16,50,84]).round(1)); np.savez(f'../north/t4103/raw_{use}_{seed}.npz',c=c,l=l)
