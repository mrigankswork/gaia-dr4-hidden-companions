"""Gaia DR4 single-visit positions: loader and linear fit.  per-CCD values averaged to one value per transit (field of view crossing)"""
import csv,sys,ast,numpy as np; csv.field_size_limit(10**9)
def load(s):
    R=list(csv.DictReader(open(f'ea/{s}.raw'))); o=[]
    arr=lambda x:np.array([np.nan if z.strip() in('null','NaN','') else float(z) for z in x.strip('()"').split(',')]) if x.startswith('(') else np.array([float(x)])
    flg=lambda x:np.array([z.strip().lower() in('true','1') for z in x.strip('()"').split(',')])
    for r in R:
        y=arr(r['centroid_pos_al']); e=arr(r['centroid_pos_error_al']); u=flg(r['used_by_agis_al']); psi=arr(r['scan_pos_angle']); t=arr(r['obs_time_tcb'])
        n=min(map(len,(y,e,psi,t))); y,e,psi,t=y[:n],e[:n],psi[:n],t[:n]; u=u[:n] if len(u)>=n else np.ones(n,bool)*u[0]; ok=u&np.isfinite(y)&np.isfinite(e)&(e>0); ok[0]=False if n==10 else ok[0]
        if ok.sum()<3: continue
        m=np.median(y[ok]); sd=1.48*np.median(abs(y[ok]-m)); ok&=abs(y-m)<max(4*sd,5*np.nanmedian(e[ok]))+50  # only absurd values
        w=1/e[ok]**2
        o.append((np.average(t[ok],weights=w)*1e-9/86400/365.25+2010-2017.5,np.average(psi[ok],weights=w),float(r['parallax_factor_al']),y[ok],e[ok],w.sum()**-.5,(float(r['obs_time_bary_corr'])*1e-9/86400),r['g_mag'],r['transit_id'],float(r['ra0']),float(r['dec0']),t[ok]*1e-9/86400/365.25+2010-2017.5,psi[ok]))
    return o
if __name__=='__main__':
    for s in sys.argv[1:]:
        o=load(s); print(s,'transits',len(o),'time %.2f..%.2f yr'%(o[0][0],o[-1][0]),'refs',len({(x[9],x[10]) for x in o}),'ccd per transit',np.mean([len(x[3]) for x in o]),'ccd err',np.median([np.median(x[4]) for x in o]))
