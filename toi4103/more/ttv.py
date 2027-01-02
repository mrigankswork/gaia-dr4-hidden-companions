"""Transit times expected from the joint orbit (Gaia + NEID), no timing data used. +z points to the observer."""
import rebound,numpy as np,pandas as pd
def times(Po=1289.,eo=.497,wo=182.,Tpo=2460436.,io=76.,mo=12.6,dO=0.,ei=.425,wi=156.,ii=89.,mi=2.4,M=1.05,P=12.27407,T0=2459754.9027,t0=2458700.,t1=2460760.):
    r=np.radians; s=rebound.Simulation(); s.G=4*np.pi**2/365.25**2; MJ=1/1047.57; s.add(m=M)
    nu=np.pi/2-r(wi); E=2*np.arctan(np.sqrt((1-ei)/(1+ei))*np.tan(nu/2)); Tp=T0-P/(2*np.pi)*(E-ei*np.sin(E)); MA=2*np.pi*(t0-Tp)/P; MO=2*np.pi*(t0-Tpo)/Po
    a=lambda m,P_:(s.G*(M+m)*P_*P_/(4*np.pi**2))**(1/3)
    s.add(m=mi*MJ,a=a(mi*MJ,P),e=ei,inc=r(ii),omega=r(wi),Omega=0.,M=MA); s.add(m=mo*MJ,a=a(mo*MJ,Po),e=eo,inc=r(io),omega=r(wo),Omega=r(dO),M=MO); s.move_to_com(); s.integrator='ias15'; p=s.particles; f=lambda:p[1].x-p[0].x; T=[]; s.t=t0; h=.25; xo=f(); to=s.t
    while s.t<t1:
        s.integrate(s.t+h); x=f()
        if xo*x<=0 and (p[1].z-p[0].z)>0:
            a_,b_=s.t-h,s.t; q=s.copy(); 
            for _ in range(6): dx=p[1].x-p[0].x; dv=p[1].vx-p[0].vx; s.integrate(s.t-dx/dv)
            T.append(s.t+(-p[0].z)*.00577551833); s.integrate(b_+1e-9)
        xo=f()
    return np.array(T)
if __name__=='__main__':
    O=pd.read_csv('transits.csv'); S={}
    for dO in (0,20,45,90,135,180): S[dO]=times(dO=dO)
    S['io104']=times(io=104.); S['mo0']=times(mo=1e-6)
    for k,T in S.items():
        n=np.round((T-2459754.9027)/12.27407).astype(int); j=np.isin(n,O.n); i=pd.Series(T,n).reindex(O.n).values; d=(O.t.values-i); w=1/O.err_min.values; A=np.c_[np.ones(len(O)),O.n]; c=np.linalg.lstsq(A*w[:,None],d*w,rcond=None)[0]; r=(d-A@c)*1440; 
        cl=np.polyfit(O.n,i,1); tt=(i-np.polyval(cl,O.n))*1440; print(k,'chi2 %.1f'%((r*w)**2).sum(),'expected shift (min)',tt.round(1).tolist())
