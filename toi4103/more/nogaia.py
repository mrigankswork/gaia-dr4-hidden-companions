"""All three data sets: draws of the Gaia+NEID fit, random direction of the nodes, weighted by the 30 transit times. usage: three.py k seconds"""
import numpy as np,pandas as pd,sys,time; from ttv import times; from joint_m import mass
k=int(sys.argv[1]); TL=float(sys.argv[2]); rng=np.random.default_rng(900+k); a=pd.read_csv('transits.csv')[['n','t','err_min']].values; b=pd.read_csv('transits_2019.csv')[['n','t','err']].values; O=np.r_[b,a]; n0=O[:,0].astype(int); Z=np.concatenate([np.load('post_rvonly_1.npy'),np.load('post_rvonly_2.npy')]); Z=Z[Z[:,-1]>-1e200]; R=[]; t0=time.time(); w=1/O[:,2]; A=np.c_[np.ones(len(O)),n0]; Aw=A*w[:,None]
while time.time()-t0<TL:
    z=Z[rng.integers(len(Z))]; p,aa,wo,W,inc,e,Po,Tp=z[:8]; e1=z[9]**2+z[10]**2; w1=np.degrees(np.arctan2(z[10],z[9])); M=rng.normal(1.05,.06); mo=mass(z,M); dO=rng.uniform(-180,180); ii=rng.choice([88.95,91.05]); mi=2.4
    try: T=times(Po=Po,eo=e,wo=wo,Tpo=2457936.875+Tp+2*Po,io=inc,mo=mo,ei=e1,wi=w1,dO=dO,ii=ii,mi=mi,M=M,t0=2458690.)
    except Exception: continue
    n=np.round((T-2459754.9027)/12.27407).astype(int); i=pd.Series(T,n); i=i[~i.index.duplicated()].reindex(n0).values
    if np.isnan(i).any(): continue
    d=(O[:,1]-i)*1440; c=np.linalg.lstsq(Aw,d*w,rcond=None)[0]; x=(((d-A@c)*w)**2).sum(); r=np.radians; ph=np.degrees(np.arccos(np.clip(np.cos(r(ii))*np.cos(r(inc))+np.sin(r(ii))*np.sin(r(inc))*np.cos(r(dO)),-1,1))); R.append((x,dO,ph,inc,ii,mo,Po,e,Tp,wo,e1,w1,M))
np.save(f'nogaia_{k}.npy',np.array(R)); print(k,len(R),'chi2 min',min(r[0] for r in R))
