import numpy as np,pandas as pd
AU=1.495978707e8; G0=pd.read_csv('gaia_orbits.csv'); import os; R=pd.read_csv('neid.csv').sort_values('ccfjdsum'); R=R[(R.flagged==0)|(os.environ.get('KEEPFLAG')=='1')]; t=R.ccfjdsum.values; v=R.ccfrvmod.values*1e3; v=v-np.median(v); s=R.dvrms.values*1e3
P1,T1=12.2740928,2459754.903759; REF=2457936.875
def kep(M,e):
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
def rvk(t,P,Tp,e,w): nu=kep(2*np.pi*(t-Tp)/P,e); return np.cos(nu+w)+e*np.cos(w)
def tptr(P,Tc,e,w): nu=np.pi/2-w; E=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(nu/2)); return Tc-P/(2*np.pi)*(E-e*np.sin(E))
def Kout(a0,plx,P,e,i): return 2*np.pi*(a0/plx)*AU*np.sin(np.radians(i))/(P*86400*np.sqrt(1-e*e))*1e3
EW=[(0.,0.)]+[(e,w) for e in np.arange(.05,.86,.05) for w in np.arange(0,2*np.pi,np.pi/15)]
C=np.array([rvk(t,P1,tptr(P1,T1,e,w),e,w) for e,w in EW]); J=np.exp(np.arange(np.log(.5),np.log(500),.2))
def best(extra,y=None,ecc=True,free=None,s=s):
    """max lnL over inner orbit, offset, K, jitter; 'extra' subtracted; free = list of extra linear columns"""
    y=v if y is None else y; y=y-extra; b=(-1e99,)
    Cc=C if ecc else C[:1]
    for j in J:
        W=1/(s*s+j*j); Z=[np.ones(len(t))]+(free or []); 
        # project out Z
        Zw=np.array(Z).T*np.sqrt(W)[:,None]; Q,_=np.linalg.qr(Zw); yw=y*np.sqrt(W); yw=yw-Q@(Q.T@yw); Xw=Cc*np.sqrt(W); Xw=Xw-(Xw@Q)@Q.T; K=(Xw@yw)/(Xw**2).sum(1); K=np.maximum(K,0); c=((yw-K[:,None]*Xw)**2).sum(1); L=-.5*c+.5*np.log(W).sum(); k=np.argmax(L)
        if L[k]>b[0]: b=(L[k],j,K[k])+EW[k if ecc else 0]
    return b
