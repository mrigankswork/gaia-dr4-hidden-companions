"""Join the parts written by measure.py, remove the FEROS night zero point (O2 lines of our own atmosphere) and apply the 'usable' rule of RULES.md. Reads no prediction. Writes batch2/measured.csv"""
import csv,glob; import numpy as np; C=299792.458; R=[]; Y=[]
for p in sorted(glob.glob('batch2/raw_*.csv')): R+=list(csv.DictReader(open(p))); Y+=list(np.load(p[:-3]+'npz')['tel'])
g=np.arange(np.log(6871),np.log(6922),1/C); Y=[np.where(np.isfinite(y),y,1.) for y in Y]; F=[i for i,r in enumerate(R) if r['instrument']=='FEROS' and float(r['snr'])>=5]; sh=np.zeros(len(R)); es=np.full(len(R),9.)
for _ in range(8):
    A=np.average([np.interp(g,g-sh[i]/C,Y[i]) for i in F],0,weights=[float(R[i]['snr'])**2 for i in F]); B=np.gradient(A,g)/C; X=np.c_[np.ones(len(g)),A-A.mean(),B-B.mean()]; I=np.linalg.inv(X.T@X)
    for i in F: y=np.interp(g,g-sh[i]/C,Y[i]); q=I@X.T@y; sh[i]-=q[2]/q[1]; es[i]=((y-X@q).std()*I[2,2]**.5*3)/abs(q[1])   # x3: neighbouring 1 km/s samples are not independent
for i,r in enumerate(R):
    ok=es[i]<.15 and r['instrument']=='FEROS'; z=(-sh[i] if ok else 0)+float(r['bary_minus_header']); r['zero_point_shift_km_s']='%.3f'%z; r['zero_point_from_O2']=int(ok); r['usable']=int(float(r['dip_over_noise'] or 0)>=5 and r['measured_km_s']!=''); r['velocity_km_s']='%.3f'%(float(r['measured_km_s'])+z) if r['measured_km_s'] else ''
R.sort(key=lambda r:(int(r['tic']),r['date'])); w=csv.DictWriter(open('batch2/measured.csv','w',newline=''),R[0],lineterminator='\n'); w.writeheader(); w.writerows(R); print(len(R),'spectra,',sum(r['usable'] for r in R),'usable, zero point from O2 for',sum(r['zero_point_from_O2'] for r in R))
