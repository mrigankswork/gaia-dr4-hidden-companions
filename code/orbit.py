"""Eccentric orbit pieces. ph = (time - mid-dip time) / period, so the companion is in front of the star at ph = 0."""
import numpy as np
def basis(ph,e,w):
    """Radial velocity of the star divided by K, for eccentricity e and the star's argument of periastron w (radians)."""
    nu=np.pi/2-w; E0=2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2),np.sqrt(1+e)*np.cos(nu/2)); m=2*np.pi*ph+E0-e*np.sin(E0); m=(m+np.pi)%(2*np.pi)-np.pi; x=m+e*np.sin(m)
    for _ in range(20): x=x-np.clip((x-e*np.sin(x)-m)/(1-e*np.cos(x)),-1,1)
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(x/2),np.sqrt(1-e)*np.cos(x/2)); return np.cos(f+w)+e*np.cos(w)
def companion_mass(P,K,M,e):
    """Companion mass (Suns) seen edge-on: P days, K km/s, M host mass in Suns."""
    F=1.036149e-7*(1-e*e)**1.5*np.abs(K)**3*P; m=(F*M*M)**(1/3)
    for _ in range(80): m=(F*(M+m)**2)**(1/3)
    return m
def grid(e,w_deg): 
    E,W=[a.ravel() for a in np.meshgrid(e,np.radians(w_deg),indexing='ij')]; k=(E>0)|(W==0); return E[k][:,None],W[k][:,None]
class Fit:
    """Best orbit at a fixed period and dip time, searched over a grid of e and w; K >= 0 and the mean velocity are solved exactly."""
    def __init__(s,t,v,err,P,T0,E,W): 
        s.v,s.w,s.n,s.E,s.W=v,1/err**2,len(t),E,W; s.B=basis((t-T0)/P,E,W); s.sw=s.w.sum(); s.vm=(v*s.w).sum()/s.sw; s.c0=((v-s.vm)**2*s.w).sum()
    def solve(s,order=None):
        B=s.B if order is None else s.B[:,order]; bm=(B*s.w).sum(1)/s.sw; C=(B-bm[:,None])*s.w; xx=(C*(B-bm[:,None])).sum(1); S=C@(s.v-s.vm); K=np.where(xx>1e-6*s.sw,np.maximum(S/np.maximum(xx,1e-12),0),0); d=2*K*S-K*K*xx; i=int(np.argmax(d)); c2=s.c0-d[i]; q=max(1.,c2/max(s.n-4,1))
        return dict(score=d[i]/q,K=K[i],eK=np.sqrt(q/max(xx[i],1e-12)),e=s.E[i,0],w=np.degrees(s.W[i,0]),chi2=c2,dof=s.n-4,gain=d,Kall=K,xx=xx,scale=q)
