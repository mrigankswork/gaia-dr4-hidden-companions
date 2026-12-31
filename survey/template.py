"""Second way to measure velocities: compare each spectrum with the average of all spectra of the same star (the idea behind SERVAL and similar codes). No line list, so it also works for red dwarfs.
python3 survey/template.py <folder with .fits> <velocities.csv from combine.py> <out.csv> [instrument] [tic tic ...]     Reads no orbit, period or prediction. Velocities are relative: each star's own mean is zero."""
import csv,sys,os,warnings; warnings.filterwarnings('ignore'); import numpy as np; from astropy.io import fits; from scipy.interpolate import CubicSpline; from multiprocessing import Pool
C=299792.458; BAD=[(5300,5345),(5880,5905),(5905,5990),(6275,6325),(6460,6590),(6860,7000)]   # HARPS gap, sodium and air lines
SET=dict(HARPS=(4400,6860,.8),FEROS=(4400,6860,1.6))
def spec(p):
    h=fits.open(p); w,f=[np.asarray(h[1].data[c][0],float) for c in('WAVE','FLUX')]; k=np.isfinite(f)&(w>4350)&(w<6900); return w[k],f[k]
def star(a):
    try: return star_(a)
    except Exception as x: print('no template velocities for',a[2],repr(x)[:80],flush=True); return []
def star_(a):
    D,ins,tic,R=a; lo,hi,st=SET[ins]; X=np.arange(np.log(lo),np.log(hi),st/C); n=len(R); S=[spec(f"{D}/{r['file']}.fits") for r in R]; bary=np.array([float(r['bary_minus_header']) for r in R]); snr=np.array([max(float(r['snr']),1) for r in R])
    ed=np.arange(np.log(lo),np.log(hi)-1e-9,2400/C); ch=[(i,j) for i,j in zip(np.searchsorted(X,ed[:-1]),np.searchsorted(X,ed[1:])) if not any(np.exp(X[i])<b and np.exp(X[min(j,len(X)-1)])>a for a,b in BAD)]
    G=[np.log(w) for w,_ in S]; Sp=[]
    for (w,f),g in zip(S,G): m=np.median(f[f>0]) if (f>0).any() else 1; Sp.append(CubicSpline(g,np.clip(f/m,-1,8)))
    v0=np.array([float(r['velocity_raw']) if r['velocity_raw'] and float(r['dip_over_noise'])>=5 else np.nan for r in R]); md=np.nanmedian(v0) if np.isfinite(v0).any() else 0.; good=np.isfinite(v0)
    v=np.where(good&(abs(v0-md)<200),v0-md,0.); use=snr>=.35*np.median(snr); xx=np.linspace(-1,1,ch[0][1]-ch[0][0])
    def grid(v): return np.array([s(X+q/C) for s,q in zip(Sp,v)])
    if good.mean()<.5:   # no velocities from the line list: start from a cross-correlation with the best spectrum
        F=grid(np.zeros(n)); k=int(np.argmax(snr)); z=lambda y:np.concatenate([(y[i:j]/np.polyval(np.polyfit(xx[:j-i],y[i:j],2),xx[:j-i])-1) for i,j in ch]); H=np.array([z(y) for y in F]); L=np.arange(-60,61); cc=np.array([[np.dot(H[i],np.roll(H[k],l)) for l in L] for i in range(n)]); v=L[cc.argmax(1)]*st; v=v-np.median(v)
    for it in range(5):
        F=grid(v); N=np.zeros_like(F)
        for i,j in ch:
            x=np.linspace(-1,1,j-i); V=np.vander(x,3); q=np.linalg.lstsq(V,F[:,i:j].T,rcond=None)[0]; N[:,i:j]=F[:,i:j]/np.where(abs((V@q).T)>1e-3,(V@q).T,1)
        W=np.where(use,snr,0)**2; T=(N*W[:,None]).sum(0)/W.sum(); r_=N-T; sd=1.4826*np.median(abs(r_[use]),0)+1e-6; ok=(abs(r_)<5*np.maximum(sd,np.median(sd))); T=(N*ok*W[:,None]).sum(0)/np.maximum((ok*W[:,None]).sum(0),1e-9); dT=np.gradient(T)/(st)
        dv=np.full((n,len(ch)),np.nan); ev=np.full((n,len(ch)),np.nan)
        for c,(i,j) in enumerate(ch):
            x=np.linspace(-1,1,j-i); A=np.c_[T[i:j],T[i:j]*x,T[i:j]*x*x,dT[i:j]];
            if not np.isfinite(A).all() or np.linalg.cond(A.T@A)>1e14: continue
            Q=np.linalg.inv(A.T@A); Y=F[:,i:j]; B=Y@A@Q; res=Y-B@A.T; s=1.4826*np.median(abs(res),1); w=abs(res)<4*s[:,None]+1e-9
            Y2=np.where(w,Y,B@A.T); B=Y2@A@Q; sig=(Y2-B@A.T).std(1); dv[:,c]=-B[:,3]/B[:,0]; ev[:,c]=sig*np.sqrt(Q[3,3])/abs(B[:,0])
        good_c=np.isfinite(dv[use]).all(0)&(np.median(ev[use],0)<8*np.nanmin(np.median(ev[use],0))); d,e=dv[:,good_c],ev[:,good_c]
        z=np.zeros(d.shape[1]); 
        for _ in range(6):
            w=1/e**2; m=(w*(d-z)).sum(1)/w.sum(1); q=d-m[:,None]; z=np.median(q[use],0); ex=1.4826*np.median(abs((q-z)[use]/e[use]),0); 
        e=e*np.maximum(ex,1); r=(d-z-m[:,None])/e; w=(abs(r)<4)/e**2; m=(w*(d-z)).sum(1)/w.sum(1); r=(d-z-m[:,None])*np.sqrt(w); err=np.sqrt(1/w.sum(1))*np.sqrt(np.maximum((r*r).sum(1)/((w>0).sum(1)-1),1)); v=v+m; v-=np.average(v[use],weights=snr[use]**2)
        if np.abs(m[use]).max()<.0005: break
    if not np.isfinite(m).any(): return []
    return [dict(tic=tic,file=r['file'],instrument=ins,bjd_tdb=r['bjd_tdb'],snr=r['snr'],velocity_km_s='%.4f'%(a+b),error='%.4f'%c,chunks=int(good_c.sum()),usable=int(c<(.05 if ins=='HARPS' else .5) and u),programme=r['programme'],bisector=r['bisector'],line_width=r['line_width']) for r,a,b,c,u in zip(R,v,bary,err,snr>=2)]
if __name__=='__main__':
    D,VP,O=sys.argv[1:4]; ins=sys.argv[4] if len(sys.argv)>4 else 'HARPS'; only=set(sys.argv[5:]); import collections as K; G=K.defaultdict(list)
    for r in csv.DictReader(open(VP)):
        if r['instrument']==ins and (not only or r['tic'] in only) and os.path.exists(f"{D}/{r['file']}.fits"): G[r['tic']].append(r)
    J=[(D,ins,t,R) for t,R in G.items() if len(R)>=5]
    with Pool(min(3,max(1,len(J)))) as p: out=sum(p.imap_unordered(star,J),[])
    w=csv.DictWriter(open(O,'w',newline=''),out[0],lineterminator='\n'); w.writeheader(); w.writerows(out)
    for t in G: q=[r for r in out if r['tic']==t and r['usable']==1]; print(t,'n',len(q),'of',len(G[t]),'median error %.1f m/s'%(1000*np.median([float(r['error']) for r in q])) if q else '')
