"""time of highest speed near the middle of the HARPS-N nights, as predicted by HARPS alone and as seen by HARPS-N alone. sine wave, rotation noise with the values of the joint planet fit"""
import sys; sys.argv=['x','none']; exec(open('t3822.py').read()); from scipy.linalg import cho_factor,cho_solve
print(len(a) if 'a' in globals() else '',len(b),len(o)); z=[-.5,0,np.log(5),np.log(19*1.4),18.7,-.68]
def post(q,Pg,T0):
    t,v,s,B=setup(q); hm=q.ins.str.startswith('H').values; n=len(t); best=None
    for amp,jh,jn in [(5,.6,1.),(4,.6,1.),(6,.6,1.),(5,1.5,1.5)]:
        K=amp**2*np.exp(-(t[:,None]-t[None])**2/2/24**2-np.sin(np.pi*(t[:,None]-t[None])/18.7)**2/2/.5**2)+400*B@B.T; K[np.diag_indices(n)]+=s**2+np.where(hm,jh,jn)**2; c=cho_factor(K); v0=v-B@np.array([np.median(v[B[:,k]>0]) for k in range(B.shape[1])]); iv=cho_solve(c,v0); rng=np.random.default_rng(1); out=[]
        for p in Pg:
            w=TAU*(t-T0)/p; X=np.c_[np.cos(w),np.sin(w)]; M=X.T@cho_solve(c,X); h=X.T@iv; th=np.linalg.solve(M,h); out.append((.5*h@th,p,th,np.linalg.inv(M)))
        l=np.array([x[0] for x in out]); W=np.exp(l-l.max()); W/=W.sum(); dr=[]
        for i in rng.choice(len(Pg),4000,p=W): th=rng.multivariate_normal(out[i][2],out[i][3]); ph=np.arctan2(th[1],th[0]); dr.append((Pg[i],ph/TAU*Pg[i],np.hypot(*th)))
        dr=np.array(dr); ph=dr[:,1]/dr[:,0]*TAU; mu=np.angle(np.exp(1j*ph).mean()); d=np.angle(np.exp(1j*(ph-mu))); print('amp %d jit %.1f/%.1f: gain %.1f P %.0f +- %.0f K %.1f +- %.1f peak %.0f +- %.0f d after %d'%(amp,jh,jn,l.max(),np.average(Pg,weights=W),dr[:,0].std(),dr[:,2].mean(),dr[:,2].std(),mu/TAU*632,d.std()/TAU*632,T0)); best=best or (mu,d.std(),dr)
    return best
Pg=np.arange(514,778.1,1.)
H=o[o.ins.str.startswith('H')]; N=b; 
print('HARPS',len(H),H.t.min() if 't' in H else ''); tN=np.median(setup(N)[0]); tH=np.median(setup(H)[0]); print('middle of HARPS %.0f, HARPS-N %.0f'%(tH,tN))
T0=round(tN); print('HARPS alone:'); h=post(H,Pg,T0); print('HARPS-N alone:'); g=post(N,Pg,T0); dd=np.angle(np.exp(1j*(h[0]-g[0]))); print('difference %.0f d = %.1f errors'%(dd/TAU*632,abs(dd)/np.hypot(h[1],g[1])))
