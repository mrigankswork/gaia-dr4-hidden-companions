"""TESS photometry at the times the velocities predict. One panel per sector; also a blind box search of each sector."""
import glob,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from astropy.io import fits; from scipy.ndimage import median_filter
PRED={'0011':(1618.700,.199),'0038':(2354.890,.130),'0065':(3091.080,.062),'0102':(4127.200,.038),'0103':(4154.466,.040)}
def load(q):
    d=fits.open(q)[1].data; n=d.names; c='PDCSAP_FLUX' if 'PDCSAP_FLUX' in n else 'KSPSAP_FLUX' if 'KSPSAP_FLUX' in n else 'DET_FLUX' if 'DET_FLUX' in n else 'FLUX'; t=np.array(d['TIME'],float); f=np.array(d[c],float); raw=np.array(d['SAP_FLUX'],float) if 'SAP_FLUX' in n else f; k=np.isfinite(t)&np.isfinite(f)
    if 'QUALITY' in n: k&=(np.array(d['QUALITY'])&~(1<<12 if 'DET_FLUX' in n else 0))==0
    t,f,raw=t[k],f[k],raw[k]; return t-(2457000 if np.median(t)>2e6 else 0),f/np.nanmedian(f),raw/np.nanmedian(raw)
def binned(t,f,w=.0417):
    b=np.floor(t/w); u=np.unique(b); return np.array([t[b==x].mean() for x in u]),np.array([np.median(f[b==x]) for x in u]),np.array([(b==x).sum() for x in u])
if __name__=='__main__':
    F=sorted(glob.glob('lc/*lc.fits')); fig,ax=plt.subplots(len(PRED),2,figsize=(15,15)); 
    for i,(s,(p,sd)) in enumerate(PRED.items()):
        for q in F:
            if f's{s}' not in q: continue
            src='QLP' if 'qlp' in q else 'TARS' if 'tars' in q else 'SPOC'; t,f,raw=load(q); T,B,_=binned(t,f); o={'QLP':0,'SPOC':.004,'TARS':.008}[src]
            ax[i,0].plot(T,B+o,'.',ms=3,label=src); m=abs(t-p)<1.3; ax[i,1].plot(t[m],f[m]+o,'.',ms=2,alpha=.35); m=abs(T-p)<1.3; ax[i,1].plot(T[m],B[m]+o,'o-',ms=3,label=src)
            # blind box search on hourly bins with a 1.5 d running median removed
            r=B/median_filter(B,37,mode='nearest'); sg=1.4826*np.median(abs(r-np.median(r))); best=[]
            for t0 in np.arange(T[0]+.2,T[-1]-.2,.02):
                a=abs(T-t0)<.12; b_=(abs(T-t0)>.17)&(abs(T-t0)<.6)
                if a.sum()>=4 and b_.sum()>=8: dep=np.median(B[b_])-B[a].mean(); best.append((dep/(B[b_].std()/a.sum()**.5+sg/a.sum()**.5),dep*1e6,t0))
            best.sort(reverse=True); out=[]
            for x in best:
                if all(abs(x[2]-y[2])>.5 for y in out): out.append(x)
                if len(out)==3: break
            print(s,src,'predicted %.2f+-%.2f'%(p,sd),'deepest boxes:',' ; '.join('%.2f depth %d ppm (%.1f)'%(y[2],y[1],y[0]) for y in out))
        for a in ax[i]: a.axvspan(p-sd,p+sd,color='r',alpha=.2)
        ax[i,0].set_title(f'sector {s}'); ax[i,0].legend(fontsize=7); y=ax[i,0].get_ylim(); ax[i,0].set_ylim(max(y[0],.99),min(y[1],1.016)); ax[i,1].set_ylim(.993,1.014)
    plt.tight_layout(); plt.savefig('dips.png',dpi=70)
