"""blue against red swing of one period. usage: color.py STAR PERIOD [nboot]"""
import sys,glob,numpy as np,pandas as pd; from astropy.io import fits; from scipy.optimize import curve_fit; TAU=2*np.pi
star,P=sys.argv[1],float(sys.argv[2]); NB=int(sys.argv[3]) if len(sys.argv)>3 else 500; D='ccf/'+star
R=pd.concat([pd.read_csv(f) for f in glob.glob('../census_rv_*.csv')]).drop_duplicates('dp'); R=R[(R.nm==star)].dropna(subset=['rv','bjd']).reset_index(drop=True); C=[];V=[];ok=[];SH=[]
for i,a in enumerate(R.ccf):
    try: h=fits.open(f'{D}/{a}.fits'); d=np.asarray(h[1].data,float); H=h[0].header
    except Exception as e: continue
    SH.append(d.shape[0]); C.append(d[:-1]); V.append((H['ESO RV START'],H['ESO RV STEP'],d.shape[1])); ok.append(i)
R=R.loc[ok].reset_index(drop=True); nv=max(v[2] for v in V); print(star,'files read',len(R),'grids',pd.Series(V).value_counts().head(3).to_dict())
def gau(v,c,a,m,s): return c-a*np.exp(-.5*((v-m)/s)**2)
SH=np.array(SH); print('orders per file',pd.Series(SH).value_counts().to_dict()); cont=[np.median(np.c_[c[:,:2],c[:,-2:]],1) for c in C]; N=[c/np.where(k>0,k,np.nan)[:,None] for c,k in zip(C,cont)]; W={}
for h in np.unique(SH):   # fixed weights, one set per file layout (old files have fewer orders)
    I=np.where(SH==h)[0]; dep=np.array([1-np.nanmin(N[i],1) for i in I]); md,mf=np.nanmedian(dep,0),np.nanmedian(np.array([cont[i] for i in I]),0); use=(md>.05)&(mf>0)&(np.isfinite(dep).mean(0)>.95); w=np.where(use,md*np.sqrt(np.maximum(mf,0)),0); cs=np.cumsum(w**2)/np.sum(w**2); W[h]=dict(w=w,blue=use&(cs<=.5),red=use&(cs>.5),all=use); print('layout',h,'files',len(I),'orders used',use.sum(),'last blue order',np.where(W[h]['blue'])[0][-1])
def speed(sel):
    o=[]
    for n,(v0,dv,k),r,h in zip(N,V,R.rv,SH):
        v=v0+dv*np.arange(k); w=W[h]['w']; m=W[h][sel]; y=np.nansum(n[m]*w[m][:,None],0)/w[m].sum()
        try: p,_=curve_fit(gau,v,y,p0=[1,.4,r,4.3]); o.append(p[2]*1e3)
        except Exception: o.append(np.nan)
    return np.array(o)
R['vb'],R['vr'],R['va']=speed('blue'),speed('red'),speed('all'); R['ins']=np.select([R.mjd<54252,R.mjd<56972,R.mjd<60380],['C98','C07','C14'],'C24'); R['t']=R.bjd-2400000; R=R[~R.mjd.between(60490.4,60492.9)&~R.mjd.between(60605.0,60605.9)]
print('our whole-profile speed minus pipeline speed: scatter %.1f m/s'%(1.4826*np.nanmedian(abs((R.va-R.rv*1e3)-np.nanmedian(R.va-R.rv*1e3)))))
R['n']=np.floor(R.t-.2); q=R.groupby('n'); O=q[['t','va','vb','vr','fwhm','bis','con']].mean().assign(s=q.e.mean()*1e3/np.sqrt(q.size()),ins=q.ins.first()).dropna().reset_index(drop=True)
bad=np.zeros(len(O),bool)
for c in('fwhm','bis','con','va'):
    for g in O.ins.unique(): m=(O.ins==g).values; z=O[c][m]-O[c][m].median(); s=1.4826*np.median(abs(z)); bad[np.where(m)[0][(abs(z)>6*s).values]]=True
print('nights',len(O),'left out',int(bad.sum())); O=O[~bad].reset_index(drop=True); G=sorted(O.ins.unique()); B=np.array([(O.ins==g)*1. for g in G]).T; t=O.t.values
def sig(y,X,ex=None):
    s=np.hypot(O.s.values*(1.5 if ex else 1),10.)
    for _ in range(4):
        b=np.linalg.lstsq(np.c_[X,B]/s[:,None],y/s,rcond=None)[0]; r=y-np.c_[X,B]@b
        for k,g in enumerate(G): m=(O.ins==g).values; s[m]=max(r[m].std()*np.sqrt(m.sum()/max(m.sum()-2,1)),3)
    return s,b,r
X2=np.c_[np.cos(TAU*(t-57000)/P),np.sin(TAU*(t-57000)/P)]; sa,ba,ra=sig(O.va.values,X2); K=np.hypot(*ba[:2]); ph=np.arctan2(ba[1],ba[0]); T=np.cos(TAU*(t-57000)/P-ph)[:,None]; print('all colours: K %.1f, leftover %.1f m/s'%(K,ra.std()))
sb,bb,rb=sig(O.vb.values,T,1); sr,br,rr=sig(O.vr.values,T,1)
def k(y,s,i): return np.linalg.lstsq(np.c_[T,B][i]/s[i][:,None],y[i]/s[i],rcond=None)[0][0]
rng=np.random.default_rng(1); Z=[]
for _ in range(NB): i=rng.integers(0,len(O),len(O)); Z.append((k(O.vb.values,sb,i),k(O.vr.values,sr,i)))
Z=np.array(Z); Q=Z[:,0]/Z[:,1]; r0=bb[0]/br[0]; print('K blue %.1f +- %.1f, K red %.1f +- %.1f, difference %.1f +- %.1f; R = %.3f +- %.3f (95%% %.3f to %.3f)'%(bb[0],Z[:,0].std(),br[0],Z[:,1].std(),bb[0]-br[0],(Z[:,0]-Z[:,1]).std(),r0,Q.std(),*np.percentile(Q,[2.5,97.5])))
for lab,y,s in(('blue',O.vb.values,sb),('red',O.vr.values,sr)): b=np.linalg.lstsq(np.c_[X2,B]/s[:,None],y/s,rcond=None)[0]; print('  free phase',lab,'K %.1f phase %.3f'%(np.hypot(*b[:2]),np.arctan2(b[1],b[0])/TAU%1))
# control: leftovers
L=[]; bi=(O.bis-O.groupby('ins').bis.transform('median')).values*1e3
for _ in range(NB): i=rng.integers(0,len(O),len(O)); L.append((np.cov(rb[i],ra[i])[0,1]/np.cov(rr[i],ra[i])[0,1],np.polyfit(bi[i],rb[i],1)[0],np.polyfit(bi[i],rr[i],1)[0]))
L=np.array(L); print('leftovers: scatter blue %.1f red %.1f; blue/red slope %.3f +- %.3f; against bisector blue %.2f +- %.2f, red %.2f +- %.2f; corr %.2f %.2f; blue-red with bisector r %.2f'%(rb.std(),rr.std(),np.cov(rb,ra)[0,1]/np.cov(rr,ra)[0,1],L[:,0].std(),np.polyfit(bi,rb,1)[0],L[:,1].std(),np.polyfit(bi,rr,1)[0],L[:,2].std(),np.corrcoef(bi,rb)[0,1],np.corrcoef(bi,rr)[0,1],np.corrcoef(bi,rb-rr)[0,1])); O.assign(rb=rb,rr=rr,ra=ra,sb=sb,sr=sr).to_csv(f'{star}_color.csv',index=False)
