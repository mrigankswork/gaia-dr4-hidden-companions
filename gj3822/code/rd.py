"""read new headers -> speeds.pkl (with star key)"""
import os,pandas as pd; from multiprocessing import Pool; from rv import rd
if __name__=='__main__':
    L=pd.read_csv('dl.csv'); old=pd.read_pickle('speeds.pkl') if os.path.exists('speeds.pkl') else None; have=set(old.file) if old is not None else set(); F=[e for e in L.exp if e not in have and os.path.exists('ccf/'+e)]
    with Pool(3) as p: O=[o for o in p.imap_unordered(rd,['ccf/'+e for e in F],chunksize=50) if o]
    d=pd.DataFrame(O,columns='star,bjd,rv,err,fwhm,bis,contrast,mask,exptime,sn50,berv,drift,drs,program,file,date,cal'.split(',')); d=d.merge(L[['exp','key','name']].rename(columns={'exp':'file'}),on='file')
    for c in('bjd','rv','err','fwhm','bis','contrast','sn50','berv'): d[c]=pd.to_numeric(d[c],errors='coerce')
    d=pd.concat([old,d]) if old is not None else d; d.to_pickle('speeds.pkl'); print(len(d),'spectra',d.key.nunique(),'stars; missing bjd',d.bjd.isna().sum(),'rv',d.rv.isna().sum(),'err',d.err.isna().sum())
