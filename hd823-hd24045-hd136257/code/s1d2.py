"""read only the calcium and H-alpha parts of each CORALIE spectrum. usage: s1d.py STAR"""
import sys,os,re,time,glob,requests,numpy as np,pandas as pd
star,part=sys.argv[1],int(sys.argv[2]); G=os.environ['LISTS']+'/'   # folder with the ESO archive lists eso_CORALIE_*.csv
E=pd.concat([pd.read_csv(f,on_bad_lines='skip') for f in sorted(glob.glob(G+'eso_CORALIE_*.csv'))]).drop_duplicates('dp_id')
E['nm']=E.target_name.astype(str).str.upper().str.replace('[ _-]','',regex=True); E=E[E.nm==star].sort_values('t_min'); s=requests.Session(); s.headers['User-Agent']='generic-client'
def get(u,a,b):
    for k in range(5):
        try:
            r=s.get(u,headers={'Range':'bytes=%d-%d'%(a,b-1)},timeout=40); r.raise_for_status(); assert r.status_code==206; return r.content[:b-a]
        except Exception as x: time.sleep(4*(k+1))
    raise IOError(u)
W={'ca':(3885.,4016.),'ha':(6540.,6590.)}
for d in list(E.dp_id)[part::2]:
    f='s1d/%s_%s.npz'%(star,d.replace(':','')); 
    if os.path.exists(f): continue
    try:
        u='https://dataportal.eso.org/dataPortal/file/'+d; T=E.set_index('dp_id').loc[d]; B0=72000; b=get(u,B0,86400); H={}; i=None
        for j in range(0,len(b)-79,80):
            if b[j:j+8]==b'XTENSION': i=j; break
        while True:
            c=b[i:i+80].decode('latin1')
            if '=' in c: k,v=c.split('=',1); H[k.strip()]=v.split(' /')[0].strip().strip("'").strip()
            i+=80
            if c[:4]=='END ': break
        start=(B0+i+2879)//2880*2880; n=int(H['NELEM']); off={}; o=start
        for k in range(1,int(H['TFIELDS'])+1): off[H['TTYPE%d'%k]]=o; o+=n*(4 if 'J' in H['TFORM%d'%k] else 8)
        rd=lambda c,a,m:np.frombuffer(get(u,off[c]+8*a,off[c]+8*(a+m)),'>f8').astype(float)
        w0=rd('WAVE_AIR',0,1)[0]; w1=rd('WAVE_AIR',n-1,1)[0]; out=dict(mjd=float(H['TMID'])-.5*float(H['TELAPSE'])/86400,bjd=float(H['TMID'])+2400000.5,berv=0.,exptime=float(H['TELAPSE']),snr=float(T.snr),s1=0.,s3=0.)
        for k,(a,z) in W.items():
            L=np.log(w1/w0); p=int(np.log(a/w0)/L*(n-1)); m=int(np.log(z/a)/L*(n-1)); 
            for c,t in (('WAVE_AIR','w'),('FLUX','f'),('ERR','e')):
                if k=='ha' and t=='e': continue
                out[k+t]=rd(c,max(p,0),m)
        assert out['caw'][0]<3890 and out['caw'][-1]>4012 and out['haw'][0]<6544 and out['haw'][-1]>6586; np.savez_compressed(f,**out); print(d,out['mjd'],out['caw'][[0,-1]],out['haw'][[0,-1]],flush=True)
    except Exception as x: print(d,'ERR',repr(x)[:100],flush=True)
