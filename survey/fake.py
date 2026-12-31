"""How often do the rules fire on fake stars? Real observing times and signal-to-noise of listed stars (exposures.csv, targets.csv), made-up velocities.   python3 survey/fake.py <targets.csv> <exposures.csv> <instrument> [stars per case]
Cases: nothing there (noise only); nothing there but a wandering star (20 m/s, correlated over 8 days); planets of several strengths."""
import csv,sys,collections as C; sys.path.insert(0,'survey'); from fit import *; from multiprocessing import Pool
rd=lambda p:list(csv.DictReader(open(p))); T=rd(sys.argv[1]); X=C.defaultdict(list); INS=sys.argv[3]; N=int(sys.argv[4]) if len(sys.argv)>4 else 60
for x in rd(sys.argv[2]):
    if x['instrument']==INS: X[x['tic']].append(x)
T=[t for t in T if len(X[t['tic']])>=10]
def one(a):
    k,K,red=a; rng=np.random.default_rng([7,k,int(K*10),int(red)]); s=T[rng.integers(len(T))]; x=X[s['tic']]; t=np.array(sorted(float(y['mjd']) for y in x))+2400000.5; sn=np.array([max(float(y['snr'] or 20),5) for y in x]); err=(.0032*40/sn if INS=='HARPS' else .03*30/sn); jit=rng.choice([.002,.004,.008]) if INS=='HARPS' else rng.choice([.06,.1,.15]); e=rng.beta(1,3.03)*.8; w=rng.uniform(0,2*np.pi); P=float(s['period_d']); T0=float(s['mid_time_bjd'])
    v=K/1000*basis(((t-T0)/P)[None,:],np.array([[e]]),np.array([[w]]))[0]+rng.normal(size=len(t))*np.hypot(err,jit)
    if red: D=abs(t[:,None]-t[None]); v+=np.linalg.cholesky(np.exp(-D/8)*(.02 if INS=='HARPS' else .1)**2+np.eye(len(t))*1e-10)@rng.normal(size=len(t))
    o=star([dict(instrument=INS,bjd_tdb='%.6f'%a,velocity_km_s=b,error=c,bisector='',line_width='') for a,b,c in zip(t,v,err)],s,(),1000,k); return K,red,o['verdict'],float(o.get('K_median',0)),float(o.get('K_lo68',0)),float(o.get('K_hi68',0)),float(o.get('K_upper95',0))
if __name__=='__main__':
    J=[(k,0,r) for k in range(4*N) for r in(0,1)]+[(k,K,0) for K in((5,10,20,40,80) if INS=='HARPS' else (50,100,200,400)) for k in range(N)]
    with Pool(3) as p: R=p.map(one,J,chunksize=4)
    for key in sorted({(r[0],r[1]) for r in R}):
        q=[r for r in R if r[:2]==key]; n=len(q); f=lambda v:sum(r[2]==v for r in q); d=[r for r in q if r[2]=='detected']; print(f'{INS} true K {key[0]:>3} m/s','wandering star' if key[1] else '','| n',n,'detected',f('detected'),'hint',f('hint'),'none',f('not detected'),'| true K inside 68% range',sum(r[4]<=key[0]<=r[5] for r in q),'| below 95% limit',sum(key[0]<=r[6] for r in q),'| K found/true when detected %.2f'%np.median([r[3]/key[0] for r in d]) if d and key[0] else '')
