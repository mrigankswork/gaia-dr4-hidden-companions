"""Cut the TESS dips of the three stars out of the public light-curve files and save them as small CSVs.
usage: extract_dips.py folder_with_fits  (any folder tree holding SPOC / TESS-SPOC light-curve files from MAST)"""
import csv,glob,sys,re,warnings; import numpy as np; from astropy.io import fits; warnings.filterwarnings('ignore')
STARS={'165795955':(79.34338,2521.47570,5.8),'199735531':(31.308685,1357.71631,2.4),'63940954':(15.478645,2122.61436,6.9)}  # period d, mid-time BJD-2457000, full duration h
for tic,(P,T0,D) in STARS.items():
    W=2.2*D/48 if D>4 else .16; rows=[]
    for p in sorted(glob.glob(sys.argv[1]+f'/**/*{tic}*lc.fits',recursive=True)):
        try: d=fits.open(p)[1].data; t=np.array(d['TIME'],float); f=np.array(d['PDCSAP_FLUX'],float); q=np.isfinite(t)&np.isfinite(f)&(d['QUALITY']==0)
        except Exception as e: print('skip',p.split('/')[-1],e); continue
        t,f=t[q],f[q]; s=int(re.search(r'-s(\d{4})[-_]',p.split('/')[-1])[1]); f/=np.median(f)
        for n in range(int(np.ceil((t[0]-T0)/P)),int(np.floor((t[-1]-T0)/P))+1):
            m=abs(t-T0-n*P)<W; x=t[m]-T0-n*P; y=f[m]; o=abs(x)>D/48*1.1
            if o.sum()<6 or (~o).sum()<4 or not((x<-D/48).any() and (x>D/48).any()): continue
            y=y/np.polyval(np.polyfit(x[o],y[o],1),x); rows+=[(s,n,round(a,6),round(b*24,4),round(c,6)) for a,b,c in zip(t[m],x,y)]
    w=csv.writer(open(f'data/dips_TIC{tic}.csv','w')); w.writerow(['tess_sector','orbit_number','bjd_tdb_minus_2457000','hours_from_mid','relative_flux']); w.writerows(rows); print(tic,len(rows),'points, sectors/orbits',sorted({r[:2] for r in rows}))
