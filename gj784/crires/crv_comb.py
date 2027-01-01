"""combine the pieces.  Reports only internal agreement: pieces against each other and repeats in one night. Nothing here knows the planet's phase or period."""
import sys,glob,numpy as np
def read(tag,skip=()):
    Z={}
    for f in sorted(glob.glob(f'nirps/out/crv/{tag}_[0-9]_[0-9].npz')):
        k=f.split('/')[-1][:-4].split('_'); k=(int(k[-2]),int(k[-1]))
        if k in skip: continue
        Z[k]=np.load(f,allow_pickle=True)
    return Z
def combine(Z,which=True,it=200):
    ks=list(Z); q=Z[ks[0]]['cell']==which; V=np.array([1e3*Z[k]['p'][q,0] for k in ks]); E=np.array([1e3*Z[k]['e'][q] for k in ks]); V=V-np.median(V,1,keepdims=True); s=np.full(len(ks),8.)
    for _ in range(it):
        W=1/(s[:,None]**2+0*E); lo=V-np.average(V,axis=0,weights=W); r=lo-np.median(lo,1,keepdims=True); W=W*np.where(abs(r)>4*s[:,None],(4*s[:,None]/np.maximum(abs(r),1e-9))**2,1); m=(W*V).sum(0)/W.sum(0); o=((V-m)*W).sum(1)/W.sum(1); V=V-o[:,None]; m=(W*V).sum(0)/W.sum(0); r=V-m; h=1-(W/W.sum(0)).mean(1); n=np.sqrt((np.minimum(r**2,(4*s[:,None])**2)).mean(1)/np.maximum(h,.15)); s=np.sqrt(s*np.clip(n,.5,1e3))
    err=np.sqrt(1/W.sum(0)); z=Z[ks[0]]; return dict(keys=ks,v=m,e=err,s=s,V=V,E=E,bjd=z['bjd'][q],berv=z['berv'][q],snr=z['snr'][q],name=z['fname'][q])
def report(tag,skip=()):
    Z=read(tag,skip); R=combine(Z); N=combine(Z,False); n=np.floor(R['bjd']-.3); rep=[R['v'][n==k]-R['v'][n==k].mean() for k in np.unique(n) if (n==k).sum()>1]; d=sum((x**2).sum() for x in rep)/sum(len(x)-1 for x in rep)
    print(tag,'pieces',len(R['keys']),'| error per spectrum from piece scatter: median %.1f m/s | repeats in one night differ by %.1f m/s (rms, %d spare) | no-cell error %.1f'%(np.median(R['e']),d**.5,sum(len(x)-1 for x in rep),np.median(N['e']))); print('   scatter of each piece:',' '.join('%d.%d:%.0f(%.0f)'%(*k,s,np.median(e)) for k,s,e in zip(R['keys'],R['s'],R['E']))); return R
if __name__=='__main__':
    for t in sys.argv[1:]: report(t)
