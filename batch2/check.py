"""Batch 2 verdicts, by the rules in RULES.md. Written and pushed before any spectrum was downloaded.
python3 batch2/check.py   reads batch2/measured.csv (file, velocity_km_s, error_km_s, usable) and the inputs of predict.py; writes batch2/verdicts.csv"""
import csv,sys; sys.path.insert(0,'batch2'); from draws import *; from scipy.stats import chi2
rd=lambda p:list(csv.DictReader(open(p))); PR=rd('batch2/predictions.csv'); ME={r['file']:r for r in rd(sys.argv[1] if len(sys.argv)>1 else 'batch2/measured.csv')}; EXTRA=dict(FEROS=.15,HARPS=.05); SKIP={'278825345'}; OUT=[]
for n,r in enumerate(rd('batch2/targets.csv')):
    rng=np.random.default_rng([2028,n]); X=[(p,ME[p['file']]) for p in PR if p['tic']==r['tic'] and p['file'] in ME and ME[p['file']]['usable']=='1']; o=dict(tic=r['tic'],toi=r['toi'],spectra_used=len(X),in68='',in95='',rms_km_s='',constant_p='',prediction_p='',swing_ratio='',verdict='not tested'); OUT.append(o)
    if r['tic'] in SKIP or len(X)<3: continue
    v=np.array([float(m['velocity_km_s']) for _,m in X]); s=np.hypot([float(m['error_km_s']) for _,m in X],[EXTRA[p['instrument']] for p,_ in X]); q=lambda k:np.array([float(p[k]) for p,_ in X]); d=draws(r,rng)[:5]
    D=np.array([velocity(*d,b) for b in q('bjd_tdb')]).T+rng.normal(size=(N,len(v)))*s; m=D.mean(0); Q=np.linalg.inv(np.cov(D.T)); dist=lambda x:np.einsum('...i,ij,...j->...',x-m,Q,x-m); pp=(1+(dist(D)>=dist(v)).sum())/(N+1); w=1/s**2; cp=chi2.sf((w*(v-(w*v).sum()/w.sum())**2).sum(),len(v)-1); a=np.percentile(D,[2.5,16,84,97.5],0); sw=v.std()/q('predicted_km_s').std()
    o.update(in68=int(((v>=a[1])&(v<=a[2])).sum()),in95=int(((v>=a[0])&(v<=a[3])).sum()),rms_km_s='%.2f'%((v-q('predicted_km_s'))**2).mean()**.5,constant_p='%.1e'%cp,prediction_p='%.4f'%pp,swing_ratio='%.2f'%sw,verdict='refuted' if pp<.01 or sw<.25 else 'confirmed' if cp<1e-4 else 'undecided')
w=csv.DictWriter(open('batch2/verdicts.csv','w',newline=''),OUT[0],lineterminator='\n'); w.writeheader(); w.writerows(OUT); [print(*o.values()) for o in OUT]
