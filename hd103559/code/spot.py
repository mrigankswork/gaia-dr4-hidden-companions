"""spot test of PLAN-HD103559.md"""
import numpy as np,pandas as pd,glob,re; from astropy.io import fits; TAU=2*np.pi; P0=3.67913; rng=np.random.default_rng(4)
def load(f):
    with fits.open(f) as F: h=F[0].header; d=F[1].data; c=F[1].columns.names; t=d['TIME']+57000-.5*0; q=d['QUALITY']
    o={}
    for k in('SAP_FLUX','PDCSAP_FLUX','KSPSAP_FLUX','DET_FLUX'):
        if k in c: y=np.array(d[k],float); m=(q==0)&np.isfinite(y)&np.isfinite(t); y=y[m]/np.median(y[m]); o[k]=(np.array(t[m],float),y)
    return h['SECTOR'],o
def binn(t,y,w=.25):
    k=np.floor(t/w); u=np.unique(k); s=[(t[k==i].mean(),np.median(y[k==i]),(k==i).sum()) for i in u]; s=np.array(s); return s[s[:,2]>.4*np.median(s[:,2]),:2].T
def orb(t): # orbit number: split at largest gap near the middle
    i=np.argmax(np.diff(t)*(np.abs(t[1:]-np.median(t))<5)); return (t>t[i])*1
def sine(t,y,P,lin=True):
    o=orb(t); B=np.array([o==0,o==1]+([(o==0)*(t-t.mean()),(o==1)*(t-t.mean())] if lin else [])).T*1.; A=np.c_[np.cos(TAU*(t-57000)/P),np.sin(TAU*(t-57000)/P),B]; b,*_=np.linalg.lstsq(A,y,rcond=None); r=y-A@b; C=np.linalg.inv(A.T@A)*r.var()*len(y)/(len(y)-A.shape[1]); return b[:2],C[:2,:2],r.std()
L=[]
for f in sorted(glob.glob('exo/tess/lc/*297060174*')):
    s,o=load(f); src='QLP' if 'qlp' in f else 'TESS-SPOC' if 'tess-spoc' in f else 'SPOC2min'
    for k,(t,y) in o.items():
        y=y*100; tb,yb=binn(t,y); R=dict(sector=s,src=src,flux=k,n=len(tb),rms=yb.std())
        for P in(P0,2*P0,9.08,4.54,P0/2):
            b,C,sd=sine(tb,yb,P); R['A%.2f'%P]=np.hypot(*b); R['e%.2f'%P]=np.sqrt(C[0,0]*2)   # 4 bins/day correlated: factor sqrt2 for safety
            if P==P0: R['c'],R['s']=b
        # injection
        b,_,_=sine(tb,yb+.25*np.cos(TAU*(tb-57000)/P0+1.),P0); b0,_,_=sine(tb,yb,P0); R['inj']=np.hypot(*(b-b0)); L.append(R)
D=pd.DataFrame(L).sort_values(['src','flux','sector']); pd.set_option('display.width',250); print('half swings in per cent'); print(D.round(3).to_string(index=False)); D.to_csv('exo/tess/spot_HD103559.csv',index=False)
for (a,b),g in D.groupby(['src','flux']): print(a,b,'mean of sectors, phase tied: %.3f +- %.3f %%; mean half swing 3.68 d %.3f, 7.36 d %.3f'%(np.hypot(g.c.mean(),g.s.mean()),np.hypot(g.c.std(),g.s.std())/np.sqrt(len(g)),g['A3.68'].mean(),g['A7.36'].mean()))
