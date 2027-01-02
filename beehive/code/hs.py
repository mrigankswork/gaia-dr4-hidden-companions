"""blind search of HARPS-N stars. usage: hs.py part nparts seconds [key ...]; writes out/<key>.json"""
import sys,os,json,time,warnings,numpy as np,pandas as pd; warnings.filterwarnings('ignore'); from scipy.optimize import least_squares
TAU=2*np.pi; C=('fwhm','bis','contrast'); HERE=os.path.dirname(os.path.abspath(__file__))
def load(key,R):
    o=R[R.key==key].copy(); o['t']=o.bjd-2400000; o=o[np.isfinite(o.t)&np.isfinite(o.rv)&np.isfinite(o.err)&(o.err>0)]; o['s']=o.err*1e3; o['v']=o.rv*1e3
    o['ins']=np.where(o.file.str.startswith('hH'),o['mask'].astype(str),o['mask'].astype(str)+np.where(o.file.str.startswith('r.'),'n','o')+np.where(o.t<56250,'0','')); o=o[o.s<5*o.s.median()]
    for _ in range(2):
        bad=np.zeros(len(o),bool)
        for g in o.ins.unique():
            m=(o.ins==g).values
            for era in(o.t<56740,o.t>=56740):
                q=m&era.values
                if q.sum()<5: continue
                for c in C: z=o[c].values[q]; z=z-np.nanmedian(z); sd=1.4826*np.nanmedian(abs(z)); bad[np.where(q)[0][abs(z)>6*max(sd,1e-6)]]=True
            z=o.v.values[m]-np.median(o.v.values[m]); bad[np.where(m)[0][abs(z)>max(30*1.4826*np.median(abs(z)),20000)]]=True
        o=o[~bad]
    o=o[o.groupby('ins').v.transform('size')>3].sort_values('t').reset_index(drop=True)
    # single nights far from their neighbours in time (wrong star or bad lamp): at most 4 % may go
    for _ in range(2):
        v=o.v.values-o.groupby('ins').v.transform('median').values; d=np.array([v[i]-np.median(np.delete(v[max(0,i-4):i+5],min(i,4))) for i in range(len(v))]); sd=1.4826*np.median(abs(d)); bad=abs(d)>max(10*sd,12)
        if bad.sum() and bad.mean()<=.04: o=o[~bad].reset_index(drop=True)
        else: break
    o=o[o.groupby('ins').v.transform('size')>3].reset_index(drop=True); return o
def basis(o,eras=False):
    B=[(o.ins==g).values*1. for g in sorted(o.ins.unique())]; B.append((o.t.values-o.t.mean())/1000)
    if eras: B.append((o.t>=56740).values*1.)
    return np.array(B).T
def kepl(t,lP,h,k,ph):
    e=min(h*h+k*k,.95); w=np.arctan2(k,h); M=TAU*(((t-57000)/np.exp(lP)-ph)%1); E=M+e*np.sin(M)
    for _ in range(50):
        d=(E-e*np.sin(E)-M)/(1-e*np.cos(E)); E=E-np.clip(d,-1,1)
        if abs(d).max()<1e-9: break
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.c_[np.cos(f+w)+e*np.cos(w)]
def lin(A,y,sg): b=np.linalg.lstsq(A/sg[:,None],y/sg,rcond=1e-10)[0]; return b,y-A@b
def jit(r,s,p): 
    j2=max((r**2).sum()/max(len(r)-p,1)-np.mean(s**2),.3**2)
    for _ in range(30): w=1/(s**2+j2); f=(w*r*r).sum()-(len(r)-p); g=(w*w*r*r).sum(); j2=max(j2+f/max(g,1e-12)*.7,.3**2)
    return np.sqrt(s**2+j2)
def pg(t,B,y,sg,P):
    W=1/sg; Q=np.linalg.qr(B*W[:,None])[0]; y=y*W; y=y-Q@(Q.T@y); z=[]
    for p in np.array_split(P,max(len(P)//600,1)):
        A=TAU*t[:,None]/p; c=np.cos(A)*W[:,None]; d=np.sin(A)*W[:,None]; c-=Q@(Q.T@c); d-=Q@(Q.T@d); a,b,x=(c*c).sum(0),(d*d).sum(0),(c*d).sum(0); e,g=c.T@y,d.T@y; z.append((e*e*b-2*e*g*x+g*g*a)/(a*b-x*x+1e-3*a*b+1e-9))
    return np.concatenate(z),(y*y).sum()
def fit(o,B,sg,Ps,x0,n=10,wd=.06,seed=0):
    t,v=o.t.values,o.v.values; k=len(Ps); rng=np.random.default_rng(seed); X=lambda p:np.hstack([kepl(t,*p[4*i:4*i+4]) for i in range(k)]); res=lambda p:lin(np.c_[X(p),B],v,sg)[1]/sg; best=None
    lo=np.concatenate([[np.log(P)-wd-(.4 if P>.6*np.ptp(t) else 0),-.95,-.95,-3] for P in Ps]); hi=np.concatenate([[np.log(P)+wd+(.8 if P>.6*np.ptp(t) else 0),.95,.95,4] for P in Ps])
    for i in range(n):
        p0=np.r_[x0,[np.log(Ps[-1])+rng.normal(0,wd/4),*rng.normal(0,.35,2),rng.uniform()]] if len(x0)==4*(k-1) else x0+rng.normal(0,.02,len(x0)); 
        try: q=least_squares(res,np.clip(p0,lo+1e-4,hi-1e-4),bounds=(lo,hi),max_nfev=40)
        except Exception: continue
        if best is None or q.cost<best.cost: best=q
    return best,X(best.x)
def run(key,R,nsh=12,mx=6):
    o=load(key,R); n=len(o); out=dict(key=key,n=n,sig=[]); 
    if n<18: return out
    t,v,s=o.t.values,o.v.values,np.hypot(o.s.values,.5); span=np.ptp(t); B=basis(o); B=B[:,np.ptp(B,axis=0)+abs(B).max(0)>0]; out.update(span=span,ins=o.ins.value_counts().to_dict(),err=float(np.median(s))); rng=np.random.default_rng(1); fr=np.arange(1/(1.6*span),1/1.1,1/span/4); P=1/fr; X=np.zeros((n,0)); x=np.zeros(0); Ps=[]; G=[o.ins.values==g for g in o.ins.unique()]
    b,r=lin(B,v,s); sg=jit(r,s,B.shape[1]); out['rms0']=float(r.std())
    for it in range(mx):
        D=np.c_[X,B]; z,c0=pg(t,D,v,sg,P); g=n/2*np.log(c0/np.maximum(c0-z,1e-9)); i=int(g.argmax()); rr=lin(D,v,sg)[1]; M=[]
        for _ in range(nsh):
            u=rr.copy()
            for m in G: j=np.where(m)[0]; u[j]=rr[rng.permutation(j)]
            zz,cc=pg(t,D,u,sg,P); M.append(float((n/2*np.log(cc/np.maximum(cc-zz,1e-9))).max()))
        A=np.c_[np.cos(TAU*t/P[i]),np.sin(TAU*t/P[i])]; b2,_=lin(np.c_[A,D],v,sg); H=[]; ph=[]
        for hm in(t<np.median(t),t>=np.median(t)):
            Dh=D[hm]; c1=(lin(Dh,v[hm],sg[hm])[1]**2/sg[hm]**2).sum(); bb,r1=lin(np.c_[A[hm],Dh],v[hm],sg[hm]); H.append(float((c1-(r1**2/sg[hm]**2).sum())/2)); ph.append(np.arctan2(bb[1],bb[0]))
        act={}; BE=basis(o,True); sel=abs(np.log(P/P[i]))<.03; sel[i]=True
        for c in C:
            u=o[c].values.astype(float); u=np.where(np.isfinite(u),u,np.nanmedian(u)); ru=lin(BE,u,np.ones(n))[1]; sd=max(ru.std(),1e-9); za,ca=pg(t,BE,u/sd,np.ones(n),P[sel]); act[c]=float((n/2*np.log(ca/np.maximum(ca-za,1e-9))).max()); act['r_'+c]=float(np.corrcoef(ru,A@b2[:2])[0,1])
        d=dict(P=float(P[i]),gain=float(g[i]),shuf=max(M),h1=H[0],h2=H[1],dph=float(abs((np.degrees(ph[0]-ph[1])+180)%360-180)),cyc=float(span/P[i]),K1=float(np.hypot(*b2[:2])),**act); good=g[i]>max(M)+3
        if not good: out['last']=d; break
        q,X2=fit(o,B,sg,Ps+[P[i]],x,n=12); 
        if q is None: break
        x=q.x; Ps=[float(np.exp(x[4*j])) for j in range(len(x)//4)]; X=X2; D=np.c_[X,B]; b3,r=lin(D,v,sg); sg=jit(r,s,D.shape[1]+4*len(Ps)); d.update(Pk=Ps[-1],Kk=float(b3[len(Ps)-1]),e=float(x[-3]**2+x[-2]**2),rms=float(r.std()),jit=float(np.sqrt(np.median(sg**2-s**2)))); out['sig'].append(d)
    out['x']=[float(q) for q in x]; out['K']=[float(q) for q in lin(np.c_[X,B],v,sg)[0][:len(Ps)]]; out['rms']=float(lin(np.c_[X,B],v,sg)[1].std()); return out
if __name__=='__main__':
    part,npt,T=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); t0=time.time(); OD='/outh/' if os.environ.get('H') else '/out/'; R=pd.read_pickle(HERE+'/speeds.pkl'); R=pd.concat([R,pd.read_pickle(HERE+'/harps.pkl')]) if os.environ.get('H') else R; R=R.replace(-9999999,np.nan); S=pd.read_csv(HERE+'/stars.csv'); os.makedirs(HERE+OD,exist_ok=True)
    ks=sys.argv[4:] or [k for k in S.key if (R.key==k).sum()>=.97*S.nights[S.key==k].iloc[0]-2][part::npt]
    for k in ks:
        f=f'{HERE}{OD}{k}.json'
        if not sys.argv[4:] and os.path.exists(f) and json.load(open(f))['n']>0: continue
        if time.time()-t0>T: print('time up'); break
        try: json.dump(run(k,R),open(f,'w'))
        except Exception as e: print(k,repr(e)[:150])
    print('part',part,'done',round(time.time()-t0))
