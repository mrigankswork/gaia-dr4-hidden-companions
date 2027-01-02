"""is there tension between HARPS alone (675 d, e 0.8) and the joint orbit (630 d, e 0.4)? white noise and correlated noise (quasi-periodic, rotation near 18 d) versions"""
import sys; sys.argv=['x','none']+sys.argv[1:]; exec(open('t3822.py').read()); from scipy.linalg import cho_factor,cho_solve
mode=sys.argv[2]
def llg(th,q):
    t,v,s,B=q; 
    if th[1]**2+th[2]**2>.9 or abs(th[3])>3 or not -3<th[5]<3 or not 0<=th[4]<100: return -1e18
    a,l,p,w=np.exp(th[6]),np.exp(th[7]),th[8],np.exp(th[9])
    if not(a<15 and 8<l<300 and 15<p<22 and .1<w<3): return -1e18
    X=hs.kepl(t,*th[:4])[:,0]*th[4]; d=t[:,None]-t[None]; K=a*a*np.exp(-d**2/2/l**2-np.sin(np.pi*d/p)**2/2/w**2)+np.diag(s**2+np.exp(2*th[5])); K+=B@B.T*1e4
    try: c=cho_factor(K,lower=True)
    except Exception: return -1e18
    r=v-np.median(v)-X; return -.5*r@cho_solve(c,r)-np.log(np.diag(c[0])).sum()
if mode=='white':
    q=setup(a); J=np.load('mc3822.npy'); J=J[J[:,6].argsort()[::-1]][:3000]; rng=np.random.default_rng(0); L=np.array([max(ll(np.r_[x[:4],k,j],q) for k in np.arange(3,13,1.) for j in(1.2,1.5,1.8)) for x in J[rng.choice(len(J),150)]]); m=best(q); print('HARPS alone: own best lnL gain %.1f; best joint-orbit shape with free K %.1f (flat = 0)'%(-m.fun-flat(q),L.max()-flat(q)))
    for emax in(.3,.5,.7,.9):
        B=None
        for s0 in range(25):
            r=np.random.default_rng(s0); x0=[np.log(r.uniform(600,700)),*r.normal(0,.3,2),r.uniform(),7,1.5]; f=lambda z: 1e9 if z[1]**2+z[2]**2>emax else -ll(z,q); k=minimize(f,x0,method='Nelder-Mead',options=dict(maxiter=2000)); B=k if B is None or k.fun<B.fun else B
        print('  e<%.1f: P %.1f e %.2f K %.1f gain %.1f'%(emax,np.exp(B.x[0]),B.x[1]**2+B.x[2]**2,B.x[4],-B.fun-flat(q)))
    # when were HARPS points taken vs phase
    ph=((a.t.values-57000)/630.4)%1; print('HARPS phase histogram',np.histogram(ph,10,(0,1))[0],'HARPS-N',np.histogram(((b.t.values-57000)/630.4)%1,10,(0,1))[0])
else:
    sets={'H':a,'N':b,'J':o}; q=setup(sets[mode]); r=np.random.default_rng(3); g0=None;B=None
    for noP in(True,False):
        bb=None
        for s0 in range(5 if mode!='J' else 2):
            x0=np.r_[[np.log(r.uniform(620,660)),*r.normal(0,.3,2),r.uniform(),0 if noP else 8,1.0],[np.log(4),np.log(40),18.3,np.log(.5)]]; x0=x0 if noP or mode!='J' else np.r_[np.load('mc3822.npy')[-1][:5],1.0,np.log(4),np.log(40),18.3,np.log(.5)]
            f=(lambda z:-llg(np.r_[6.4,0,0,0,0,z],q)) if noP else (lambda z:-llg(z,q)); k=minimize(f,x0[5:] if noP else x0,method='Nelder-Mead',options=dict(maxiter=500 if noP else 1800,adaptive=True)); bb=k if bb is None or k.fun<bb.fun else bb
        if noP: g0=-bb.fun; print(mode,'noise only lnL',round(g0,1),'amp %.1f decay %.0f rot %.2f'%(np.exp(bb.x[1]),np.exp(bb.x[2]),bb.x[3]))
        else: x=bb.x; print(mode,'with orbit gain %.1f: P %.1f e %.2f K %.2f jit %.1f amp %.1f decay %.0f rot %.2f'%(-bb.fun-g0,np.exp(x[0]),x[1]**2+x[2]**2,x[4],np.exp(x[5]),np.exp(x[6]),np.exp(x[7]),x[8]))
