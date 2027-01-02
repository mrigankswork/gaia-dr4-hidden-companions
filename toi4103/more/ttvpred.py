"""Before looking at the 2019-2020 transit times: what does each model say?  Straight line (no companion) against the joint orbit (Gaia + NEID draws, aligned nodes). Both use only the 18 transit times of 2021-2024 for the average period."""
import numpy as np,pandas as pd; from ttv import times
O=pd.read_csv('transits.csv'); Z=np.concatenate([np.load('post_joint_1.npy'),np.load('post_joint_2.npy')]); Z=Z[Z[:,-1]>-1e200]; rng=np.random.default_rng(5); Z=Z[rng.choice(len(Z),60)]; N0=np.arange(-83,-57); R=[]
def fit(i): 
    d=O.t.values-i.reindex(O.n).values; w=1/O.err_min.values; A=np.c_[np.ones(len(O)),O.n]; c,*_=np.linalg.lstsq(A*w[:,None],d*w,rcond=None); r=(d-A@c)*1440*w; return c,(r*r).sum()
from joint_m import mass
for z in Z:
    p,a,w,W,inc,e,Po,Tp=z[:8]; e1=z[9]**2+z[10]**2; w1=np.degrees(np.arctan2(z[10],z[9])); mo=mass(z); T=times(Po=Po,eo=e,wo=w,Tpo=2457936.875+Tp+2*Po,io=inc,mo=mo,ei=e1,wi=w1,t0=2458690.); n=np.round((T-2459754.9027)/12.27407).astype(int); i=pd.Series(T,n); c,x=fit(i); R.append(np.r_[x,(i.reindex(N0)+c[0]+c[1]*N0).values])
R=np.array(R); lin=pd.Series(2459754.9027+12.27407*np.arange(-90,80),np.arange(-90,80)); c,x=fit(lin); L=(lin.reindex(N0)+c[0]+c[1]*N0).values; w=1/O.err_min.values; A=np.c_[np.ones(len(O)),O.n]; C=np.linalg.inv((A*w[:,None]).T@(A*w[:,None])); eL=np.sqrt(np.einsum('ij,jk,ik->i',np.c_[np.ones(len(N0)),N0],C,np.c_[np.ones(len(N0)),N0]))
d=(R[:,1:]-L)*1440; Q=pd.DataFrame(dict(n=N0,t_line=L,err_line_min=eL,shift_min=np.median(d,0),shift_err=(np.percentile(d,84,axis=0)-np.percentile(d,16,axis=0))/2)); Q.to_csv('ttv_prediction.csv',index=False); print('chi2 of 2021-2024 times: line %.1f, joint draws median %.1f (%.1f-%.1f)'%(x,*np.percentile(R[:,0],[50,16,84]))); print(Q.round(3).to_string(index=False))
