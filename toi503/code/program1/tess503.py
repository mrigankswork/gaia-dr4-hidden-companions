import requests,json,os,io,numpy as np
from astropy.io import fits
import re
s=requests.Session();s.headers.update({'User-Agent':'generic-client'})
req={'service':'Mast.Caom.Filtered','params':{'columns':'obs_id,sequence_number,target_name,provenance_name,dataRights','filters':[{'paramName':'target_name','values':['186812530']},{'paramName':'obs_collection','values':['TESS']},{'paramName':'provenance_name','values':['SPOC']}]},'format':'json','pagesize':100,'page':1}
r=s.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(req)},timeout=30)
print(r.status_code,r.text[:180],flush=True)
obs=[x['obs_id'] for x in r.json()['data'] if x['obs_id'].endswith('-s') and str(x.get('dataRights')).lower()=='public']
print(obs,flush=True)
for k in sorted(obs):
 if not re.fullmatch('[a-z0-9-]+',k) or os.path.exists(k+'.npz'):continue
 u='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/'+k+'_lc.fits'
 r=s.get(u,timeout=40)
 if r.status_code in (401,403):break
 if not r.ok or len(r.content)<10000:continue
 h=fits.open(io.BytesIO(r.content));d=h[1].data;m=(d['QUALITY']==0)&np.isfinite(d['PDCSAP_FLUX']);t=d['TIME'][m];y=d['PDCSAP_FLUX'][m];e=d['PDCSAP_FLUX_ERR'][m]
 print(k,len(y),np.min(t),np.max(t),np.median(e/y),flush=True);np.savez(k+'.npz',t=t+2457000,y=y/np.median(y),e=e/np.median(y),sap=d['SAP_FLUX'][m],crowd=h[1].header.get('CROWDSAP'))
