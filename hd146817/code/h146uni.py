"""HD 146817: all 78 HARPS spectra from ONE pipeline (ESO DRS 3.5, mask G2). Locked test repeated without mixing pipelines"""
import numpy as np,pandas as pd,glob
d=pd.concat([pd.read_csv('exo/leads/HD146817_harps_files_54.csv'),pd.read_csv('exo/leads/HD146817_harps_files_rest.csv')]).dropna(subset=['rv']).drop_duplicates('dp'); E=pd.concat([pd.read_csv(f,on_bad_lines='skip') for f in glob.glob('eso_HARPS_*.csv')]).drop_duplicates('dp_id').set_index('dp_id').t_min; d['t']=d.dp.map(E)+.505; d['e']=d.noise*1e3; d['v']=d.rv*1e3; d['n']=np.floor(d.t-.2)
g=lambda q:pd.Series(dict(t=q.t.mean(),v=np.average(q.v,weights=q.e**-2),e=(q.e**-2).sum()**-.5,fw=q.fwhm.mean()*1e3,bi=q.bis.mean()*1e3,co=q.con.mean(),k=len(q))); N=d.groupby('n').apply(g,include_groups=False).reset_index(); N.to_csv('exo/leads/HD146817_HARPS_eso.csv',index=False)
H=pd.read_csv('exo/leads/HD146817_HARPS_nights.csv').rename(columns={'n':'night'}); o=N.merge(H,left_on='n',right_on='night',suffixes=('','_d')); z=o.v-o.rv; k=np.polyfit(o.t-o.t.mean(),z,1); print('files',len(d),'nights',len(N),'| ESO minus DACE over %d shared nights: %.2f, scatter %.2f, drift %.1f m/s per year'%(len(o),z.mean(),z.std(),k[0]*365.25))
F=pd.read_csv('exo/leads/HD146817_forecast.csv')
for lab,D in(('all, ESO pipeline',N),('first part',N[N.t<59900]),('second part',N[N.t>59900])):
    f=np.interp(D.t,F.mjd,F.rv); f=f-f.mean(); v=(D.v-D.v.mean()).values; j=1.5
    for _ in range(8): w=1/(D.e.values**2+j*j); X=np.c_[np.ones(len(D)),f]; C=np.linalg.inv(X.T@(X*w[:,None])); b=C@(X.T@(v*w)); r=v-X@b; j=np.sqrt(max(r.var(ddof=2)-np.mean(D.e**2),.04))
    r1=v-f; print('%s: %d nights, b = %.2f +- %.2f (%.1f errors); scatter raw %.2f, after forecast %.2f, fitted %.2f'%(lab,len(D),b[1],C[1,1]**.5,b[1]/C[1,1]**.5,v.std(),(r1-r1.mean()).std(),r.std()),{c:round(float(np.corrcoef(D[c],v)[0,1]),2) for c in('fw','bi','co')})
f=np.interp(N.t,F.mjd,F.rv); v=N.v-N.v.mean()
X=np.c_[np.ones(len(N)),f-f.mean(),(N.fw-N.fw.mean())/N.fw.std(),(N.co-N.co.mean())/N.co.std()]; C=np.linalg.inv(X.T@X); b=C@(X.T@v); r=v-X@b; s=r.std(ddof=4); print('with line width and contrast taken out: b = %.2f +- %.2f'%(b[1],s*C[1,1]**.5),'scatter %.2f'%r.std())
