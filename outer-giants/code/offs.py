# size of the HARPS June-2015 step: absolute pipeline speeds (DRS) against template speeds (MLC), per star and mask; and the step of quiet reference stars
import pandas as pd,numpy as np
d=pd.read_csv('../rvbank/HARPS_RVBank_ver02.csv',low_memory=False,usecols=['target','BJD','RV_mlc_nzp','e_RV_mlc_nzp','RV_drs_nzp','e_RV_drs_nzp','RV_drs','MASK','FWHM_DRS','PROGPI','SA']); d['t']=d.BJD-2400000; d['post']=d.t>57170; d['n']=np.floor(d.t-.2)
d['nm']=d.target.astype(str).str.replace('[ _-]','',regex=True).str.upper()
for s in('HD216770','HD190647','HD44219'):
    x=d[d.nm==s]; print('==',s); print(x.groupby(['post','MASK']).agg(n=('n','nunique'),mlc=('RV_mlc_nzp','median'),drs=('RV_drs_nzp','median'),drsraw=('RV_drs','median'),t0=('t','min'),t1=('t','max')).round(1).to_string())
    for p in(False,True): y=x[x.post==p]; print('   mlc minus drs, post',p,(y.RV_mlc_nzp-y.RV_drs_nzp).median().round(1),'spread',(y.RV_mlc_nzp-y.RV_drs_nzp).std().round(1))
# reference: stars with >=15 nights before and after, one mask G2 both, quiet (scatter < 4 m/s each side)
L=[]
for s,x in d[d.MASK=='G2'].groupby('nm'):
    a,b=x[~x.post],x[x.post]
    if a.n.nunique()>=12 and b.n.nunique()>=8 and 1.4826*np.median(abs(a.RV_drs_nzp-a.RV_drs_nzp.median()))<3.5 and 1.4826*np.median(abs(b.RV_drs_nzp-b.RV_drs_nzp.median()))<3.5: L.append((s,b.RV_drs_nzp.median()-a.RV_drs_nzp.median(),b.RV_mlc_nzp.median()-a.RV_mlc_nzp.median(),a.FWHM_DRS.median()))
L=pd.DataFrame(L,columns=['s','drs','mlc','fwhm']); print('quiet reference stars',len(L)); print(L[['drs','mlc']].describe(percentiles=[.05,.16,.5,.84,.95]).round(1).to_string())
