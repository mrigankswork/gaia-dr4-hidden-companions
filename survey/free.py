"""Exploration: which stars move far more than their errors, and on what orbit? No TESS period is used. python3 survey/free.py <velocities.csv> <targets.csv> <out.csv>
A Kepler orbit is searched at every period from 0.6 to 400 days (e up to 0.8). The best 30 are polished. 'misfit' is the left-over scatter in units of the errors (1 = perfect); 'misfit_shuffled' is the best that 8 random reorderings of the same velocities reach. TESS periods that match, or match a simple ratio, are noted."""
import csv,sys; sys.path.insert(0,'code'); import numpy as np,collections as C; from orbit import basis; from multiprocessing import Pool; from scipy.optimize import least_squares
PH,EE,WW=[a.ravel() for a in np.meshgrid(np.arange(0,1,.05),[0,.2,.4,.6,.8],np.radians(np.arange(0,360,45)),indexing='ij')]; k=(EE>0)|(WW==0); PH,EE,WW=PH[k],EE[k],WW[k]
def scan(t,v,s,Ps):
    w=1/s**2; best=np.zeros((len(v),len(Ps))); arg=np.zeros((len(v),len(Ps)),int); m=(v*w).sum(1)/w.sum(); y=v-m[:,None]; c0=(y*y*w).sum(1)
    for i,P in enumerate(Ps):
        B=basis((t-t[0])[None,:]/P-PH[:,None],EE[:,None],WW[:,None]); B=B-((B*w).sum(1)/w.sum())[:,None]; xx=(B*B*w).sum(1); K=(y*w)@B.T/np.maximum(xx,1e-9); g=K*K*xx*(K>0)*(xx>1e-3*w.sum()); arg[:,i]=g.argmax(1); best[:,i]=g.max(1)
    return best/c0[:,None],arg,c0
def refine(t,v,s,Ps,g,arg,top):
    # polish the best coarse orbits; returns (left-over rms, P, e, K) sorted
    o=[]; done=[]
    for i in np.argsort(-g):
        P=Ps[i]
        if any(abs(P/q-1)<.01 for q in done): continue
        done.append(P); a=arg[i]; f=lambda p:_res(p,t,v,s)[0]
        for e0 in {max(EE[a],.05),.6}:
            try: r=least_squares(f,[P,PH[a],e0,WW[a]],bounds=([P*.93,-3,0,-20],[P*1.07,3,.93,20]),x_scale=[P*.005,.02,.05,.2],max_nfev=60); q,K=_res(r.x,t,v,s); o.append((float(np.sqrt((q*q).sum()/max(len(t)-6,1))),r.x[0],r.x[2],abs(K)))
            except Exception: pass
        if len(done)>=top: break
    return sorted(o)
def _res(p,t,v,s):
    b=basis((t-t[0])[None,:]/p[0]-p[1],np.array([[p[2]]]),np.array([[p[3]]]))[0]; A=np.c_[b,np.ones(len(t))]/s[:,None]; c=np.linalg.lstsq(A,v/s,rcond=None)[0]; return v/s-A@c,c[0]
def star(a):
    tic,R,S=a; t,v,s=[np.array([float(r[q]) for r in R]) for q in('bjd_tdb','velocity_km_s','error')]; k=abs(v-np.median(v))<100; t,v,s=t[k],v[k],s[k]; n=len(t); j=.003 if R[0]['instrument']=='HARPS' else .1; s=np.hypot(s,j); ex=np.sqrt(((v-np.average(v,weights=1/s**2))**2/s**2).sum()/(n-1)); o=dict(tic=tic,signals='|'.join(x['signal'] for x in S),n=n,span_d=round(np.ptp(t)),scatter_m_s=round(1000*v.std()),error_m_s=round(1000*np.median(s)),excess=round(ex,1))
    if ex<5 or n<9: return o
    s2=np.hypot(s,.15*v.std()); span=np.ptp(t); step=min(.02,.12/max(span,1)*1.); Ps=[]; P=400.
    while P>.6 and len(Ps)<9000: Ps.append(P); P-=max(P*P*.10/span,P*2e-4) if P*P*.10/span<P*.02 else P*.02
    Ps=np.array(Ps); rng=np.random.default_rng(1); V=np.array([v]+[v[rng.permutation(n)] for _ in range(8)]); g,arg,_=scan(t,V,s2,Ps); i=int(g[0].argmax())
    r=refine(t,v,s,Ps,g[0],arg[0],30); sh=min(refine(t,V[q],s,Ps,g[q],arg[q],10)[0][0] for q in range(1,9)); b=r[0]; alt=[x for x in r if abs(x[1]/b[1]-1)>.03 and x[0]<2.5*b[0]][:1]; hit=''
    for x in S:
        for q in(1,2,.5,3,1/3):
            if x['period_d'] and abs(b[1]/float(x['period_d'])/q-1)<.02: hit=f"{x['signal']} x{q:.2g}"
    return dict(o,best_period_d=round(b[1],3),e=round(b[2],2),K_m_s=round(1000*b[3]),misfit=round(b[0],1),misfit_shuffled=round(sh,1),clear=int(b[0]<.2*sh),another_period_nearly_as_good=round(alt[0][1],3) if alt else '',matches_tess=hit)
if __name__=='__main__':
    rd=lambda p:list(csv.DictReader(open(p))); G=C.defaultdict(list); S=C.defaultdict(list); [S[r['tic']].append(r) for r in rd(sys.argv[2])]; [G[r['tic'],r['instrument']].append(r) for r in rd(sys.argv[1]) if r['usable']=='1']
    with Pool(3) as p: out=[o for o in p.imap_unordered(star,[(k[0],R,S[k[0]]) for k,R in G.items() if len(R)>=6])]
    out.sort(key=lambda o:-o['excess']); keys=max(out,key=len); w=csv.DictWriter(open(sys.argv[3],'w',newline=''),keys,lineterminator='\n',restval=''); w.writeheader(); w.writerows(out); [print(*[f'{a} {b}' for a,b in o.items()]) for o in out if len(o)>8]
