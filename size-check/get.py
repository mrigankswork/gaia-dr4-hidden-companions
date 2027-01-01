"""TESS light curves (SPOC 2-min, TESS-SPOC FFI, QLP) of three stars from MAST."""
import json,time,urllib.request,urllib.parse,os,sys
from concurrent.futures import ThreadPoolExecutor as TP
def mast(req):
    b=urllib.parse.urlencode({'request':json.dumps(req)}).encode()
    return json.load(urllib.request.urlopen(urllib.request.Request('https://mast.stsci.edu/api/v0/invoke',b),timeout=50))['data']
os.makedirs("tess",exist_ok=True); jobs=[]
for tic in sys.argv[1:]:
    o=mast(dict(service='Mast.Caom.Filtered',format='json',pagesize=500,page=1,params=dict(columns='obsid,obs_id,provenance_name,sequence_number,t_exptime,dataURL',filters=[dict(paramName='obs_collection',values=['TESS','HLSP']),dict(paramName='target_name',values=[tic]),dict(paramName='dataproduct_type',values=['timeseries'])])))
    for r in o:
        u=r.get('dataURL') or ''
        if r['provenance_name'] in('SPOC','TESS-SPOC','QLP'): print(tic,r['provenance_name'],r['sequence_number'],r['t_exptime'],u.split('/')[-1]); 
        if u.endswith('.fits') and r['provenance_name'] in('SPOC','TESS-SPOC','QLP') and 'fast' not in u: jobs.append((tic,r['provenance_name'],r['sequence_number'],u))
def dl(j):
    t,p,s,u=j; f=f'tess/{t}_{p}_{s:03d}.fits'
    if os.path.exists(f): return f
    for k in range(3):
        try: d=urllib.request.urlopen('https://mast.stsci.edu/api/v0.1/Download/file?uri='+urllib.parse.quote(u),timeout=50).read(); open(f,'wb').write(d); return f
        except Exception as e: x=e
    return f'FAIL {f} {x}'
with TP(6) as p:
    for x in p.map(dl,jobs): print(x)
