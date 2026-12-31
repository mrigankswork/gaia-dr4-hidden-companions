"""Velocities only (HARPS + Gaia DR4): orbit, then predicted mid-dip times in every TESS sector."""
import sys; sys.path.insert(0,sys.argv[1]); from orb import *; import glob; from astropy.io import fits
J=.01
def res(p,full=False):
    P,Tp,e,w,K,g,dg=p; r=np.r_[(v-g-K*rv(t,P,Tp,e,w))/np.hypot(s,J),(gv-g-dg-K*rv(gt,P,Tp,e,w))/gs]; return np.r_[r,dg/.3]
r=least_squares(res,[27.2613,2460748.664,.5604,np.radians(198.5),6.111,12.712,0],x_scale=[.01,.01,.001,.01,.01,.01,.1]); C=np.linalg.inv(r.jac.T@r.jac); e=np.sqrt(np.diag(C)); x=r.x
for n,a,b in zip('P Tp e w K g dg'.split(),x,e): print(n,'%.5f +- %.5f'%((np.degrees(a),np.degrees(b)) if n=='w' else (a,b)))
print('chi2 HARPS %.1f/16, Gaia %.1f/%d'%((res(x)[:16]**2).sum(),(res(x)[16:16+len(gt)]**2).sum(),len(gt)))
def tc(p,front=True):
    P,Tp,e,w=p[:4]; f=(np.pi/2 if front else -np.pi/2)-w; E=2*np.arctan2(np.sqrt(1-e)*np.sin(f/2),np.sqrt(1+e)*np.cos(f/2)); M=E-e*np.sin(E); return Tp+P*(M/2/np.pi)
rng=np.random.default_rng(1); D=rng.multivariate_normal(x,C,4000); D=D[(D[:,2]>0)&(D[:,2]<.95)]
T=np.array([tc(d) for d in D]); 
ref=2460090.96
for q in sorted(glob.glob(W+'/lc/*qlp*.fits')) if (W:=sys.argv[1]) else []:
    d=fits.open(q)[1].data; a=np.array(d['TIME'],float); a=a[np.isfinite(a)]+2457000; sec=q.split('_s')[1][:4]
    for front in (True,False):
        T=np.array([tc(z,front) for z in D]); t0=np.median(T); n=np.arange(np.floor((a[0]-t0)/x[0]),np.ceil((a[-1]-t0)/x[0])+1)
        for k in n:
            z=T+k*D[:,0]; m,sd=np.median(z),z.std()
            if a[0]-1<m<a[-1]+1: print('sector',sec,'span %.2f-%.2f'%(a[0]-2457000,a[-1]-2457000),'dip' if front else 'far-side dip','predicted at BTJD %.3f +- %.3f'%(m-2457000,sd))
T=np.array([tc(z) for z in D]); k=np.round((ref-np.median(T))/x[0]); z=T+k*D[:,0]; print('listed dip time 2460090.96; velocities predict %.3f +- %.3f'%(np.median(z),z.std())); np.save(W+'/post_v.npy',D)
