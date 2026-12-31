"""The script that made data/eso_predictions.csv before any ESO spectrum was downloaded (only the paths were changed since). Gaia times were still in TCB here, 20 s off, which does not matter at this precision.
python3 code/predict_eso.py out.csv   (seed 11; grid e 0-0.92 in 0.02, w in 5 deg; errors inflated by the square root of reduced chi-square when above 1; mid-exposure times)"""
import sys,csv,datetime; R=''; sys.path.insert(0,'code'); import numpy as np; from orbit import *; from velocities import load
OBS=dict(TIC63940954="""ADP.2016-12-06T13:14:52.556 57704.22647959 1500
ADP.2016-11-16T01:01:50.134 57707.15682 1200
ADP.2016-12-06T13:14:52.680 57714.25781854 1200
ADP.2017-01-05T09:06:13.202 57733.14305295 1200
ADP.2017-01-05T09:06:13.140 57736.0827187 1200
ADP.2017-01-05T09:06:13.094 57737.22906933 1200
ADP.2017-01-05T09:06:13.216 57740.08408173 1200
ADP.2021-08-20T09:06:04.829 59421.41473289 1500
ADP.2021-10-06T14:22:02.968 59484.26474206 1500
ADP.2021-10-06T14:22:03.038 59486.24647607 1500
ADP.2021-11-09T07:36:48.145 59497.3270216 1500
ADP.2021-11-09T07:36:48.321 59501.31797105 1500
ADP.2021-11-09T07:36:48.815 59515.27495519 1500
ADP.2022-01-28T10:26:04.323 59544.27825981 1200""",TIC199735531="""ADP.2025-01-22T08:01:16.551 60656.09744662 1500
ADP.2025-01-22T08:01:16.681 60660.0686395 1500
ADP.2025-03-17T21:31:30.892 60713.03306656 2250
ADP.2025-03-17T21:31:31.362 60724.01917551 1500
ADP.2025-03-17T21:31:31.695 60731.02168207 1500
ADP.2025-03-17T21:31:31.779 60733.0104955 1500""")
from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation; import astropy.units as u
site=EarthLocation.from_geodetic(-70.7346*u.deg,-29.2584*u.deg,2347*u.m); rng=np.random.default_rng(11); out=[]
for tic,P,T0,ra,de in(('TIC63940954',15.478645,2459122.61436,36.06607,-19.96845),('TIC199735531',31.308685,2458357.71631,22.51942,-46.75767)):
    t,v,s=load(f'data/rv_{tic}.csv',tdb=False); E,W=grid(np.arange(0,.93,.02),np.arange(0,360,5)); F=Fit(t,v,s,P,T0,E,W); b=F.solve(); L=np.where(b['Kall']>0,np.exp((b['gain']-b['gain'].max())/2/b['scale'])/np.sqrt(b['xx']),0); q=rng.choice(len(L),20000,p=L/L.sum()); K=b['Kall'][q]+rng.normal(size=20000)*np.sqrt(b['scale']/b['xx'][q]); e,w=E[q,0],W[q,0]
    Bm=(basis((t-T0)/P,E,W)*F.w).sum(1)/F.sw; g=F.vm-K*Bm[q]+rng.normal(size=20000)*np.sqrt(b['scale']/F.sw); print(tic,'Gaia-only: K %.2f e %.2f w %.0f'%(b['K'],b['e'],b['w']))
    for l in OBS[tic].split('\n'):
        d,m,x=l.split(); T=Time(float(m)+float(x)/2/86400,format='mjd',scale='utc',location=site); bj=(T.tdb+T.light_travel_time(SkyCoord(ra*u.deg,de*u.deg))).jd; p=np.percentile(g+K*np.array([basis(np.array((bj-T0)/P),np.array([[a]]),np.array([[c]]))[0,0] for a,c in zip(e[:3000],w[:3000])]) if 0 else g+K*basis((bj-T0)/P,E,W)[q,0],[2.5,16,50,84,97.5])
        out.append(dict(target=tic,file=d,bjd_tdb='%.5f'%bj,phase='%.4f'%(((bj-T0)/P)%1),predicted_km_s='%.2f'%p[2],lo68='%.2f'%p[1],hi68='%.2f'%p[3],lo95='%.2f'%p[0],hi95='%.2f'%p[4])); print(out[-1])
w=csv.DictWriter(open(sys.argv[1],'w'),out[0]); w.writeheader(); w.writerows(out)
