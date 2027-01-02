"""final numbers with the star's own noise (quasi-periodic, near the rotation) in the model. usage gp3822.py seed seconds [drs|circ]"""
import sys,time; seed,T=int(sys.argv[1]),float(sys.argv[2]); opt=sys.argv[3] if len(sys.argv)>3 else ''; sys.argv=['x','none']; exec(open('t3822.py').read()); from scipy.linalg import cho_factor,cho_solve
t,v,s,B=setup(o)
if opt=='drs':
    h=pd.read_csv('../../rvbank/HARPS_RVBank_ver02.csv',low_memory=False); h=h[h.target=='GJ3822']; w=np.interp(t,np.sort(h.BJD.values.astype(float))-2400000,h.sort_values('BJD').RV_drs_nzp.values.astype(float)); hh=o.ins.str.startswith('H').values; print('HARPS: other reduction minus first, scatter %.2f'%np.std((w-v)[hh])); v=np.where(hh,w-np.median(w[hh]),v)
v=v-B@np.array([np.median(v[B[:,k]>0]) for k in range(B.shape[1])]); N=(B[:,0]>0); dt=t[:,None]-t[None]; BB=B@B.T*400.; ty=[('H' in g) for g in sorted(o.ins.unique())]; hm=np.zeros(len(t),bool)
for k,f in enumerate(ty): hm|=f&(B[:,k]>0)
# th: lnP h k ph K | lnjH lnjN lnamp lndecay rot lnw
def lp(z):
    e=z[1]**2+z[2]**2
    if opt=='circ' and e>1e-6: return -1e18
    if e>.9 or not 0<=z[4]<60 or not np.log(300)<z[0]<np.log(1500) or abs(z[3])>2 or not(-3<z[5]<2.5 and -3<z[6]<2.5 and 0<z[7]<2.8 and 2<z[8]<5.7 and 15<z[9]<23 and -2<z[10]<1): return -1e18
    K=np.exp(2*z[7])*np.exp(-dt**2/2/np.exp(2*z[8])-np.sin(np.pi*dt/z[9])**2/2/np.exp(2*z[10]))+BB; K[np.diag_indices(len(t))]+=s**2+np.exp(2*np.where(hm,z[5],z[6]))
    try: c=cho_factor(K,lower=True,overwrite_a=True,check_finite=False)
    except Exception: return -1e18
    r=v-(hs.kepl(t,*z[:4])[:,0]*z[4] if z[4]>0 else 0); return -.5*r@cho_solve(c,r,check_finite=False)-np.log(np.diag(c[0])).sum()
rng=np.random.default_rng(seed); J=np.load('mc3822.npy'); J=J[rng.choice(len(J),28)]; W=np.c_[J[:,:5],rng.normal(-.5,.3,28),rng.normal(0,.3,28),rng.normal(1.5,.1,28),rng.normal(3.2,.2,28),rng.normal(18.7,.3,28),rng.normal(-.7,.15,28)]
if opt=='circ': W[:,1:3]=0
L=np.array([lp(w) for w in W]); C=[]; t0=time.time(); n=0
while time.time()-t0<T:
    for h in(0,1):
        I=np.arange(h,28,2); Q=rng.choice(np.arange(1-h,28,2),len(I)); z=(1+rng.uniform(size=len(I)))**2/2; Y=W[Q]+z[:,None]*(W[I]-W[Q]); l=np.array([lp(y) for y in Y]); d=8 if opt=='circ' else 10; ok=np.log(rng.uniform(size=len(I)))<d*np.log(z)+l-L[I]; W[I[ok]]=Y[ok]; L[I[ok]]=l[ok]
    n+=1; C.append(np.c_[W,L])
C=np.concatenate(C[n//3:]); np.save(f'gp_{seed}{opt}.npy',C); 
x0=C[C[:,-1].argmax()].copy(); f=lambda q:-lp(np.r_[x0[0],0,0,0,0,q]); m=minimize(f,x0[5:11],method='Nelder-Mead',options=dict(maxiter=700,adaptive=True)); print(seed,opt,'steps',n,'best lnL %.1f, no planet %.1f, gain %.1f'%(C[:,-1].max(),-m.fun,C[:,-1].max()+m.fun)); show(C[:,:6]); print('   rot %.2f (%.2f %.2f) decay %.0f amp %.1f jit H %.1f N %.1f'%(*np.percentile(C[:,9],[50,16,84]),np.exp(np.median(C[:,8])),np.exp(np.median(C[:,7])),np.exp(np.median(C[:,5])),np.exp(np.median(C[:,6]))))
