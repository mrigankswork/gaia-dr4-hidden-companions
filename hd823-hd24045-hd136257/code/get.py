# CORALIE CCF headers for given Gaia ids
import sys,os,io,csv,glob,urllib.request,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor as TP
from astropy.io import fits
from eso import tap
INS,N=sys.argv[1],int(sys.argv[2]); ids=sys.argv[3:]
c=pd.read_csv('../exo_match.csv',dtype={'gaia_dr4_id':str}).set_index('gaia_dr4_id')
E=pd.concat([pd.read_csv(f,on_bad_lines='skip') for f in glob.glob(f'../eso_{INS}_*.csv')]).drop_duplicates('dp_id').dropna(subset=['s_ra'])
def g(j):
    p,a=j; f=f'ccf/{a}.fits'.replace(':','_')
    for k in range(3):
        try:
            if not os.path.exists(f):
                b=urllib.request.urlopen('https://dataportal.eso.org/dataPortal/file/'+a,timeout=40).read(); fits.getheader(io.BytesIO(b),0); open(f,'wb').write(b)
            H=fits.getheader(f,0); q=lambda s:H.get('ESO QC '+s,np.nan)
            return dict(dp=p,ccf=a,obj=H.get('OBJECT'),mjd=H.get('MJD-OBS'),bjd=q('BJD'),berv=q('BERV'),rv=q('CCF RV'),e=q('CCF RV ERROR'),fwhm=q('CCF FWHM'),efwhm=q('CCF FWHM ERROR'),bis=q('CCF BIS SPAN'),ebis=q('CCF BIS SPAN ERROR'),con=q('CCF CONTRAST'),mask=q('CCF MASK'),pipe=H.get('ESO PRO REC1 PIPE ID'),exptime=H.get('EXPTIME'),ra=H.get('RA'),dec=H.get('DEC'),sky=q('SCIRED CHECK'),drift=q('SCIRED DRIFT CHECK'),snr=q('ORDER35 SNR'),raw=H.get('ESO PRO REC1 RAW1 NAME'),catg=H.get('ESO PRO REC1 RAW1 CATG'))
        except Exception as x:
            err=x
    return dict(dp=p,ccf=a,obj='ERR '+repr(err)[:60])
for i in ids:
    o='rv/%s_%s.csv'%(INS,i)
    if os.path.exists(o): continue
    r=c.loc[i]; m=(abs(E.s_dec-r.dec)<25/3600)&(abs(E.s_ra-r.ra)*np.cos(np.radians(r.dec))<25/3600); d=list(E[m].dp_id); L=[]
    for k in range(0,len(d),150): L+=list(csv.reader(io.StringIO(tap("select product_id,archive_id from phase3v2.product_files where eso_category='ANCILLARY.CCF' and product_id in (%s)"%','.join("'%s'"%x for x in d[k:k+150])))))[1:]
    with TP(N) as p: R=pd.DataFrame(p.map(g,L))
    R.to_csv(o,index=False); print(i,r.tgt,len(d),len(L),'ok',int(R.rv.notna().sum()) if 'rv' in R else 0,flush=True)
