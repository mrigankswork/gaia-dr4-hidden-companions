"""Tests of a detection that do not trust the TESS timing.  python3 survey/vet.py <velocities.csv> <targets.csv> SIGNAL...
1 blind: which period from 0.7 to 200 days fits best, with nothing known from TESS? 2 phase: with the period fixed, when does the orbit say the dip is? 3 halves: K from the first and second half of the spectra and from odd and even ones. 4 what is left after removing the planet."""
import csv,sys; sys.path[:0]=['code','survey']; import numpy as np; from fit import prep,pick_trend
rd=lambda p:list(csv.DictReader(open(p)))
def ls(t,v,s,g,Ps,extra=None,tr=False,j=0.):
    U=np.array([(g==x)*1. for x in np.unique(g)]+([(t-t.mean())/np.ptp(t)] if tr else [])+([] if extra is None else list(extra))); w=1/(s*s+j*j); L=np.linalg.cholesky((U*w)@U.T); Q=np.linalg.solve(L,U); pr=lambda y:y-((y*w)@Q.T)@Q; r=pr(v); c0=(w*r*r).sum(); out=[]
    for P in Ps:
        A=np.array([pr(np.sin(2*np.pi*t/P)),pr(np.cos(2*np.pi*t/P))]); M=(A*w)@A.T; b=(A*w)@r
        try: x=np.linalg.solve(M,b)
        except Exception: x=np.zeros(2)
        out.append((b@x,x[0],x[1]))
    return c0,np.array(out)
def main():
    G={}; T={r['signal']:r for r in rd(sys.argv[2])}
    for r in rd(sys.argv[1]):
        if r['usable']=='1': G.setdefault(r['tic'],[]).append(r)
    for nm in sys.argv[3:]:
        q=T[nm]; D=prep(G[q['tic']]); t,v,s,ins,g=D; P,T0=float(q['period_d']),float(q['mid_time_bjd']); tr=pick_trend(D); n=len(t); span=np.ptp(t); f=np.arange(1/200,1/.7,.12/span); Ps=1/f
        lj=lambda j,a:np.array([ls(t,v,s,g,[p],a,tr,j)[0] for p in[1e9]])[0]; J=np.array([.0005,.001,.002,.004,.007,.012,.02,.035,.06])
        # extra scatter chosen for the model with the planet at the TESS period
        def ll(j): c,o=ls(t,v,s,g,[P],None,tr,j); return -.5*(c-o[0,0])-.5*np.log(s*s+j*j).sum()
        j=J[np.argmax([ll(x) for x in J])]; c0,o=ls(t,v,s,g,Ps,None,tr,j); i=np.argsort(-o[:,0]); top=[]; 
        for k in i:
            if all(abs(f[k]-x)>1.5/span for x in top): top.append(f[k])
            if len(top)==4: break
        print(f'== {nm} n {n} span {span:.0f} d, trend {tr}, extra scatter {1000*j:.1f} m/s'); at=ls(t,v,s,g,[P],None,tr,j)[1][0]; print('  1 blind best periods:',' '.join('%.4f (%.1f)'%(1/x,ls(t,v,s,g,[1/x],None,tr,j)[1][0,0]) for x in top),'| TESS period %.4f (%.1f), aliases of it: %s'%(P,at[0],' '.join('%.3f'%(1/abs(1/P+d)) for d in(1.0027,-1.0027))))
        K=np.hypot(at[1],at[2]); ph=np.arctan2(at[2],at[1]); # v = K sin(2pi t/P + ph); dip where v falls through zero: phase = pi
        td=P*(np.pi-ph)/2/np.pi; tm=t.mean(); td+=round((tm-td)/P)*P; tt=T0+round((tm-T0)/P)*P; d=(td-tt+P/2)%P-P/2; eph=1/np.sqrt(at[0]); print('  2 dip time from velocities minus TESS: %.3f +- %.3f d (%.1f sigma, chance %.0f%%), TESS drift at these dates %.3f d'%(d,P*eph/2/np.pi,abs(d)/(P*eph/2/np.pi),200*abs(d)/P,abs(tm-T0)/P*float(q['period_err_d'] or 0)))
        S=-np.sin(2*np.pi*(t-T0)/P); o_=np.argsort(t); hv={'first half':np.isin(np.arange(n),o_[:n//2]),'second half':np.isin(np.arange(n),o_[n//2:]),'odd':np.isin(np.arange(n),o_[::2]),'even':np.isin(np.arange(n),o_[1::2])}; R=[]
        for a,m in hv.items():
            w=1/(s[m]**2+j*j); A=np.array([S[m]]+[(g[m]==x)*1. for x in np.unique(g[m])]).T; C=np.linalg.inv((A.T*w)@A); x=C@((A.T*w)@v[m]); R.append('%s %.1f+-%.1f'%(a,1000*x[0],1000*C[0,0]**.5))
        print('  3 K by half (circular, m/s):',', '.join(R)); c1,o1=ls(t,v,s,g,Ps,[S],tr,j); top=[]
        for k in np.argsort(-o1[:,0]):
            if all(abs(f[k]-x)>1.5/span for x in top): top.append(f[k])
            if len(top)==3: break
        rng=np.random.default_rng(1); w=1/(s*s+j*j); A=np.array([S]+[(g==x)*1. for x in np.unique(g)]).T; x=np.linalg.solve((A.T*w)@A,(A.T*w)@v); r=v-A@x; sh=np.sort([ls(t,r[p:=rng.permutation(n)],s[p],g,Ps[::2],None,False,j)[1][:,0].max() for _ in range(12)])
        print('  4 left over: rms %.1f m/s, best periods in it:'%(1000*r.std()),' '.join('%.3f (%.1f, K %.1f)'%(1/x,*(lambda z:(z[0],1000*np.hypot(z[1],z[2])))(ls(t,v,s,g,[1/x],[S],tr,j)[1][0])) for x in top),'| shuffled: up to %.1f'%sh[-1])
if __name__=='__main__': main()
