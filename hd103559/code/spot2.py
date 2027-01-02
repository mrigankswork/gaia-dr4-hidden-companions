"""amendment (after seeing spot.py): the star's own spin is modelled together with the 3.679-d and 7.358-d waves. one light curve per sector (SPOC 2 min; TESS-SPOC for 11; QLP SAP for 99)."""
import sys; exec(open('exo/tess/spot.py').read().split('L=[]')[0]); from scipy.optimize import minimize_scalar
pick=[('SPOC2min','SAP_FLUX',f) for f in sorted(glob.glob('exo/tess/lc/tess20*297060174*s_lc.fits'))]+[('TESS-SPOC','SAP_FLUX',glob.glob('exo/tess/lc/*tess-spoc*s0011*')[0]),('QLP','SAP_FLUX',glob.glob('exo/tess/lc/*qlp*s0099*')[0])]
S=[]
for a,k,f in pick: s,o=load(f); t,y=o[k]; tb,yb=binn(t,y*100); S.append((s,tb,yb))
S.sort(key=lambda z:z[0])
def des(t,Ps,ext):
    o=orb(t); B=[(o==0)*1.,(o==1)*1.]; x=(t-t.mean())/10
    if ext: B.append(x)
    for P in Ps: B+= [np.cos(TAU*(t-57000)/P),np.sin(TAU*(t-57000)/P)]
    return np.array(B).T
def chi(P,t,y,n=2): A=des(t,[P/i for i in range(1,n+1)],True); b,*_=np.linalg.lstsq(A,y,rcond=None); return ((y-A@b)**2).sum()
print('1. best spin period, all sectors together (own spots in each sector, period + half period)'); G=np.arange(3,16,.02); T=np.array([[chi(p,t,y)/y.var()/len(y) for p in G] for s,t,y in S]); tot=np.array([[len(y)*np.log(chi(p,t,y)) for p in G] for s,t,y in S]); print('  together %.2f d; per sector'%G[tot.sum(0).argmin()],{s:round(G[x.argmin()],2) for (s,_,_),x in zip(S,tot)},'; cost at 7.358 d worse by',round(.5*(np.interp(7.358,G,tot.sum(0))-tot.sum(0).min())/4,1),'(ln L, 1 independent point per day)')
PR=G[tot.sum(0).argmin()]; print('2. joint fit: spin %.2f d + 3 harmonics + wave at P'%PR)
for P in(3.67913,7.35826):
    c=[];
    for s,t,y in S:
        A=des(t,[PR,PR/2,PR/3,P],True); b,*_=np.linalg.lstsq(A,y,rcond=None); r=y-A@b; rho=np.corrcoef(r[1:],r[:-1])[0,1]; infl=(1+rho)/(1-rho); C=np.linalg.inv(A.T@A)*r.var()*infl*len(y)/(len(y)-A.shape[1]); inj=.25*np.cos(TAU*(t-57000)/P+1.); b2,*_=np.linalg.lstsq(A,y+inj,rcond=None); c.append((b[-2],b[-1],C[-1,-1]**.5,C[-2,-2]**.5)); print('  P %.3f sector %d: half swing %.3f +- %.3f %%; rest scatter %.3f; spin half swing %.2f; planted 0.25 comes back %.2f'%(P,s,np.hypot(*b[-2:]),np.sqrt((C[-1,-1]+C[-2,-2])/2),r.std(),np.ptp(des(t,[PR,PR/2,PR/3],True)[:,3:]@b[3:9])/2,np.hypot(*(b2-b)[-2:])))
    c=np.array(c); w=1/c[:,2:]**2; m=(c[:,:2]*w[:,::-1]).sum(0)/w[:,::-1].sum(0); e=w.sum(0)**-.5; d=rng.normal(size=(20000,2))*e.mean()+m; print('  P %.3f, one steady wave in all sectors: %.3f +- %.3f %%, below %.3f %% (95 %%)'%(P,np.hypot(*m),e.mean(),np.quantile(np.hypot(*d.T),.95)))
