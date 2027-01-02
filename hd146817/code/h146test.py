import numpy as np,pandas as pd,glob
d=pd.read_csv('exo/leads/HD146817_harps_files.csv').dropna(subset=['rv']); E=pd.concat([pd.read_csv(f,on_bad_lines='skip') for f in glob.glob('eso_HARPS_*.csv')]).drop_duplicates('dp_id').set_index('dp_id').t_min; d['t']=d.dp.map(E)+.505; d['e']=d.noise*1e3; d['v']=d.rv*1e3; d['n']=np.floor(d.t-.2); H=pd.read_csv('exo/leads/HD146817_HARPS_nights.csv').rename(columns={'n':'night'})
g=lambda q:pd.Series(dict(t=q.t.mean(),v=np.average(q.v,weights=q.e**-2),e=(q.e**-2).sum()**-.5,fw=q.fwhm.mean()*1e3,bi=q.bis.mean()*1e3,co=q.con.mean(),k=len(q))); N=d.groupby('n').apply(g,include_groups=False).reset_index()
o=N.merge(H,left_on='n',right_on='night',suffixes=('','_d')); z=o.v-o.rv; z0=z.median(); sp=1.4826*np.median(abs(z-z0)); print('files',len(d),'overlap nights',len(o),'pipeline offset %.2f spread %.2f m/s'%(z0,sp))
L=N[N.t>H.t.max()+.5]; A=pd.DataFrame(dict(t=np.r_[H.t,L.t],v=np.r_[H.rv,L.v-z0],e=np.r_[H.e,L.e],fw=np.r_[H.ccf_fwhm,L.fw],bi=np.r_[H.ccf_bispan,L.bi],co=np.r_[H.ccf_contrast,L.co],src=['dace']*len(H)+['eso']*len(L))).sort_values('t').reset_index(drop=True); A.to_csv('exo/leads/HD146817_HARPS_all.csv',index=False)
F=pd.read_csv('exo/leads/HD146817_forecast.csv'); 
for lab,D in(('DACE nights',A[A.src=='dace']),('later nights',A[A.src=='eso']),('all',A)):
    f=np.interp(D.t,F.mjd,F.rv); f=f-f.mean(); v=(D.v-D.v.mean()).values; j=1.5
    for _ in range(8): w=1/(D.e.values**2+j*j); X=np.c_[np.ones(len(D)),f]; C=np.linalg.inv(X.T@(X*w[:,None])); b=C@(X.T@(v*w)); r=v-X@b; j=np.sqrt(max(r.var(ddof=2)-np.mean(D.e**2),.04))
    r1=v-f; print('%s: %d nights MJD %.0f-%.0f, b = %.2f +- %.2f (%.1f errors), scatter raw %.2f, after forecast %.2f, fitted %.2f; slope %.1f m/s per 600 d'%(lab,len(D),D.t.min(),D.t.max(),b[1],C[1,1]**.5,b[1]/C[1,1]**.5,v.std(),(r1-r1.mean()).std(),r.std(),np.polyfit(D.t,v,1)[0]*600),{c:round(float(np.corrcoef(D[c],v)[0,1]),2) for c in('fw','bi','co')})
