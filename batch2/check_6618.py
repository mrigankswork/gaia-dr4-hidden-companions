"""TOI-6618 looked at three ways: Gaia and ESO together, ESO alone, Gaia alone, with both sets of ESO velocities. Then: do the line shapes follow the velocity, as they would if a faint blended star caused the signal?  python3 batch2/check_6618.py (1 min)"""
import sys; sys.argv=sys.argv[:1]; sys.path.insert(0,'batch2'); import glob; from masses import *; from scipy.interpolate import CubicSpline; from scipy.stats import pearsonr
r=next(x for x in rd('batch2/targets.csv') if x['tic']=='350432166'); second=[dict(d,tic=d['star']) for d in rd('batch2/measured_blind_second.csv')]; pick=lambda src:[d for d in src if d['tic']==r['tic'] and d['usable']=='1' and d['file'] not in EX]; rng=np.random.default_rng(5); M=float(r['host_mass_sun'])
for name,src in(('first',ME),('second, blind',second)):
    for lab,g,e in(('Gaia and ESO',1,1),('ESO alone',0,1),('Gaia alone',1,0)):
        b,Cv,J,t,v,s,tg,vg,eg=solve(r,pick(src),bool(g),bool(e)); X=rng.multivariate_normal(b.x,Cv,20000); ec=X[:,0]**2+X[:,1]**2; X,ec=X[ec<.9],ec[ec<.9]; m=companion_mass(X[:,3],np.abs(X[:,2]),rng.normal(M,.12*M,len(ec)).clip(.1),ec)*1047.57
        print('%-14s %-13s K %.2f +- %.2f km/s   e %.2f +- %.2f   %.1f Jupiters (68%%: %.1f to %.1f)'%(name,lab,X[:,2].mean(),X[:,2].std(),ec.mean(),ec.std(),*np.percentile(m,[50,16,84])),flush=True)
L={}
for f in sorted(glob.glob('batch2/raw_*.npz')): z=np.load(f); L.update({str(n):(z['V'],c) for n,c in zip(z['files'],z['ccf'])})
def shape(V,c,v0):
    """Bisector span (middle of the upper part of the line minus middle of the lower part) and width at half depth, km/s."""
    m=np.abs(V-v0)<60; V,c=V[m],c[m]; far=np.abs(V-v0)>25; base=np.polyval(np.polyfit(V[far]-v0,c[far],1),V-v0); x=np.linspace(V[0],V[-1],12000); y=CubicSpline(V,1-c/base if np.median(c)>.3 else base-c)(x); i=int(np.argmax(np.where(np.abs(x-v0)<8,y,-9)))
    ends=lambda h:(x[i-np.argmax(y[i::-1]<h*y[i])],x[i+np.argmax(y[i:]<h*y[i])]); mid=lambda lo,hi:np.mean([np.mean(ends(h)) for h in np.linspace(lo,hi,11)]); a,b=ends(.5); return mid(.15,.4)-mid(.6,.88),b-a
D=pick(ME); v=np.array([float(d['velocity_km_s']) for d in D]); B=np.array([shape(*L[d['file']],float(d['measured_km_s'])) for d in D])
for i,n in enumerate(('bisector span','line width')): print('%-14s scatter %.2f km/s, correlation with velocity %+.2f (p = %.2f)'%(n,B[:,i].std(),*pearsonr(v,B[:,i])))
