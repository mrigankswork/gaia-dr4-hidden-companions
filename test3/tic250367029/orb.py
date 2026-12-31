import csv,sys,numpy as np; sys.path.insert(0,'code'); from velocities import load; from scipy.optimize import least_squares
R=[r for r in csv.DictReader(open('test3/velocities.csv')) if r['tic']=='250367029']; t=np.array([float(r['bjd_tdb']) for r in R]); v=np.array([float(r['velocity_km_s']) for r in R]); s=np.array([float(r['error']) for r in R]); gt,gv,gs=load('test3/gaia_rv/TIC250367029.csv')
def rv(t,P,Tp,e,w):
    m=(2*np.pi*(t-Tp)/P+np.pi)%(2*np.pi)-np.pi; x=m+e*np.sin(m)
    for _ in range(60): x=x-np.clip((x-e*np.sin(x)-m)/(1-e*np.cos(x)),-.7,.7)
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(x/2),np.sqrt(1-e)*np.cos(x/2)); return np.cos(f+w)+e*np.cos(w)
def solve(P,Tp,e,w,jit=.01,gaia=False):
    b=rv(t,P,Tp,e,w); W=1/(s**2+jit**2); A=np.c_[b,np.ones(len(t))]; c=np.linalg.lstsq(A*W[:,None]**.5,v*W**.5,rcond=None)[0]; return c,(v-A@c)
def fit(P,Tp,e,w,jit=.01):
    f=lambda p:solve(p[0],p[1],p[2],p[3],jit)[1]/np.hypot(s,jit); r=least_squares(f,[P,Tp,e,w],bounds=([P*.8,Tp-P,.0,-20],[P*1.25,Tp+P,.95,20]),x_scale=[.1,.1,.05,.1],max_nfev=300); return r.cost*2,r.x
if __name__=='__main__':
    out=[]
    for P in np.arange(20,75,.7):
        b=(1e18,)
        for e in(.5,.65,.8):
            for w in np.radians(np.arange(150,240,15)):
                for Tp in(2460747.5,2460748.2,2460748.8):
                    r=solve(P,Tp,e,w)[1]; c=((r/np.hypot(s,.01))**2).sum(); b=min(b,(c,P,Tp,e,w))
        try: c,x=fit(*b[1:]); out.append((c,*x))
        except Exception as q: print(q)
    out.sort(); seen=[]
    for o in out:
        if all(abs(o[1]-q)>.02 for q in seen):
            seen.append(o[1]); (K,g),r=solve(*o[1:]); gb=rv(gt,*o[1:]); o2=np.average(gv-K*gb,weights=1/gs**2); print('chi2 %.1f (16 pts) P %.4f Tp %.3f e %.4f w %.1f K %.3f g %.3f rms %.1f m/s | Gaia chi2 %.0f of %d, steady %.0f, offset %.2f'%(o[0],o[1],o[2],o[3],np.degrees(o[4])%360,K,g,r.std()*1000,(((gv-K*gb-o2)/gs)**2).sum(),len(gv),(((gv-np.average(gv,weights=1/gs**2))/gs)**2).sum(),o2-g))
        if len(seen)>7: break
