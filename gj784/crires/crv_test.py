"""the posted test (PREDICTION-2.md).  crv_test.py check  -> only what may be seen before the curve is opened;  crv_test.py open -> tests C and D"""
import sys,json,numpy as np; sys.path.insert(0,'nirps'); import crv_comb as c; from scipy.optimize import minimize_scalar
P0,K0,EK=6.65855,4.94,.68; NEW=2460460   # June 2024 onwards = not in the 2025 paper
def curve(t,P=P0): w=2*np.pi/P*(t-2459500); return -2.867*np.sin(w)+4.027*np.cos(w)
def nights(R):
    n=np.floor(R['bjd']); w=R['e']**-2; return np.array([[np.average(R['bjd'][n==k],weights=w[n==k]),np.average(R['v'][n==k],weights=w[n==k]),w[n==k].sum()**-.5,(n==k).sum()] for k in np.unique(n)])
def gls(A,v,e):
    """weighted fit with a free extra scatter (restricted maximum likelihood)"""
    def f(s,full=False):
        w=1/(e*e+s*s); H=(A*w[:,None]).T@A; b=np.linalg.solve(H,A.T@(w*v)); r=v-A@b; L=.5*(w*r*r).sum()-.5*np.log(w).sum()+.5*np.linalg.slogdet(H)[1]; return (b,np.linalg.inv(H),s,L) if full else L
    s=minimize_scalar(f,bounds=(0,40),method='bounded',options=dict(xatol=1e-3)).x; s=0. if f(0.)<=f(s) else s; return f(s,True)
def swing(t,v,e): b,V,s,L=gls(np.c_[np.ones(len(t)),curve(t)],v,e); return b[1]*K0,V[1,1]**.5*K0,s
def verdict(k,e): return 'PASS' if k>=3*e and abs(k-K0)<2*np.hypot(e,EK) else 'FAIL' if k+2*e<2.5 else 'UNDECIDED'
def rand(t,v,e,n=2000,seed=1):
    """how many random periods (2-40 d, even in frequency, free phase) lower the scatter as much as the predicted period with free phase, and how many randomly timed copies of the predicted curve give as large a swing"""
    g=np.random.default_rng(seed); s=gls(np.ones((len(t),1)),v,e)[2]; w=1/(e*e+s*s)
    def chi(A): b=np.linalg.solve((A*w[:,None]).T@A,A.T@(w*v)); return (w*(v-A@b)**2).sum(),b
    o=np.ones(len(t)); F=lambda P:chi(np.c_[o,np.sin(2*np.pi*t/P),np.cos(2*np.pi*t/P)])[0]; t=t-2459500; a=F(P0); Q=1/g.uniform(1/40,1/2,n); free=sum(F(P)<=a for P in Q); cv=lambda P,ph:chi(np.c_[o,K0*np.cos(2*np.pi*t/P+ph)])[1][1]; b0=chi(np.c_[o,curve(t+2459500)])[1][1]; locked=sum(cv(P,ph)>=b0 for P,ph in zip(Q,g.uniform(0,2*np.pi,n))); return free,locked,n
def main(tag,mode):
    R=c.report(tag); N=nights(R); t,v,e,_=N.T; new=t>NEW; print('nights %d, of which %d new; median error of a night %.1f m/s; scatter of the nights %.1f m/s'%(len(t),new.sum(),np.median(e),v.std(ddof=1)))
    for lab,q in (('all',new|~new),('new',new)):
        s=gls(np.ones((q.sum(),1)),v[q],e[q])[2]; w=1/(e[q]**2+s*s); A=np.c_[np.ones(q.sum()),curve(t[q])]; print('  %s nights: extra scatter %.1f m/s, error of the swing will be %.2f m/s -> a planet of 4.94 m/s would be %.1f errors'%(lab,s,np.linalg.inv((A*w[:,None]).T@A)[1,1]**.5*K0,K0/(np.linalg.inv((A*w[:,None]).T@A)[1,1]**.5*K0)))
    if mode=='check':
        I=nights(c.combine(c.read(tag+'i'))); d=I[:,1]-v; cv=curve(t); A=np.c_[np.ones(len(t)),cv]; b=np.linalg.lstsq(A,d,rcond=None)[0]; r=d-A@b; print('fake planet added to the spectra: %.0f %% comes back (+- %.0f %%), leftover %.2f m/s'%(100*b[1],100*r.std()/cv.std()/len(t)**.5,r.std())); return
    np.savetxt('nirps/out/crv/nights.csv',np.c_[t,v,e,_],delimiter=',',header='bjd,velocity_ms,error_ms,spectra',fmt=['%.5f','%.2f','%.2f','%d'],comments='')
    for lab,q in (('TEST C, all nights',new|~new),('TEST D, new nights only',new),('(for interest: the paper\'s nights only)',~new)):
        k,ek,s=swing(t[q],v[q],e[q]); print('%s: n=%d signed swing %.2f +- %.2f m/s (extra scatter %.1f) -> %s; %.1f joint errors from 4.94'%(lab,q.sum(),k,ek,s,verdict(k,ek),abs(k-K0)/np.hypot(ek,EK))); print('    random: %d of %d periods do as well with free timing; %d of %d random curves give as large a swing'%(*[rand(t[q],v[q],e[q])[i] for i in (0,2)],*[rand(t[q],v[q],e[q])[i] for i in (1,2)]))
if __name__=='__main__': main(sys.argv[2] if len(sys.argv)>2 else 'h',sys.argv[1])
