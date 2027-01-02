"""HD 103559: can light from a second, hidden star with its own 3.679-d motion make the 61 m/s swing? line shapes + colour + brightness"""
import sys,numpy as np; sys.argv=['x']; exec(open('exo/lead.py').read().split("if __name__=='__main__'")[0]); from scipy.optimize import least_squares,brentq; P=3.67913
# 1. limits from the data: swing of width and bisector at P and P/2, by season-safe zero points, resampled in 30-day blocks
o=cs.prep(cs.R[cs.R.nm=='HD103559']); bad=np.zeros(len(o),bool)
for c in('bi','fw','co'):
    for g in o.ins.unique(): m=(o.ins==g).values; z=o[c][m]-o[c][m].median(); s=1.4826*np.median(abs(z)); bad[np.where(m)[0][(abs(z)>6*s).values]]=True
o=o[~bad].reset_index(drop=True); t=o.t.values; G=[(o.ins==g).values*1. for g in sorted(o.ins.unique())]; rng=np.random.default_rng(2); bl=np.unique(np.floor(t/30),return_inverse=True)[1]; I=[np.where(bl==i)[0] for i in range(bl.max()+1)]; LIM={}
for c in('bi','fw'):
    for h in(1,2):
        A=np.array(G+[np.cos(TAU*h*t/P),np.sin(TAU*h*t/P)]).T; y=o[c].values; f=lambda i:np.hypot(*np.linalg.lstsq(A[i],y[i],rcond=None)[0][-2:]); d=[f(np.concatenate([I[j] for j in rng.integers(len(I),size=len(I))])) for _ in range(600)]; LIM[c,h]=np.quantile(d,.95); print('%s swing at P/%d: %.1f m/s, 95 %% below %.1f'%({'bi':'bisector','fw':'width'}[c],h,f(slice(None)),LIM[c,h]))
# 2. blend model: two Gaussian lines of width FWHM w1, w2; second star gives share f of the light, sits at velocity D, swings K2
x=np.arange(-25,25.01,.25); ph=np.arange(24)/24*TAU
def meas(prof):
    q=np.array([1.,0,4.25,0]); g=lambda q:q[0]*np.exp(-.5*((x-q[1])/q[2])**2)+q[3]; q=least_squares(lambda q:(g(q)-prof)[abs(x)<20],q,method='lm').x; d=prof-q[3]; d=d/d.max(); i=d.argmax(); lev=np.linspace(.05,.95,46); L=np.interp(lev,d[:i+1],x[:i+1]); R=np.interp(-lev,-d[i:],x[i:]); b=(L+R)/2; top=b[(lev<.4)&(lev>.1)].mean(); bot=b[(lev<.9)&(lev>.6)].mean(); return q[1]*1e3,abs(q[2])*2354.8,(top-bot)*1e3
def amp(f,D,K2,w2):
    M=np.array([meas((1-f)*np.exp(-.5*(x/4.25)**2)+f*(10/w2)*np.exp(-.5*((x-D-K2*np.sin(p))/(w2/2.3548))**2)) for p in ph]); F=lambda y,h:np.hypot((y*np.cos(h*ph)).mean(),(y*np.sin(h*ph)).mean())*2; return F(M[:,0],1),F(M[:,1],1),F(M[:,1],2),F(M[:,2],1),F(M[:,2],2)
print('share of light, allowed velocity offsets D (km/s) for which all four line-shape limits hold, K2 needed'); ok=[]
for w2 in(8.,10.,14.):
    for f in(.01,.02,.03,.05,.08,.12,.2,.3,.4):
        al=[]
        for D in np.arange(0,16.1,1.):
            lo,hi=.05/f*.3,min(.061/f*6,25.); a=lambda k:amp(f,D,k,w2)[0]-61.; g=np.geomspace(.061/f*.5,hi,7); v=[a(k) for k in g]; j=[i for i in range(6) if v[i]<0<=v[i+1]]
            if not j: continue
            k=brentq(a,g[j[0]],g[j[0]+1],xtol=.01); m=amp(f,D,k,w2)
            if m[1]<LIM['fw',1] and m[2]<LIM['fw',2] and m[3]<LIM['bi',1] and m[4]<LIM['bi',2]: al.append((D,round(k,2)))
        print('  width %2.0f  share %.2f:'%(w2,f),al[:6],'...' if len(al)>6 else ''); ok.append((w2,f,len(al)))
# 3. colour: allowed temperature of the second star from R = K(430 nm)/K(589 nm) between .933 and 1.039 (locked run), .959 and 1.066 (Astra)
B=lambda l,T:1/np.expm1(1.43878e7/l/T); T1=5600.
for a,b in((.933,1.039),(.959,1.066)): r=lambda T:B(430,T)/B(430,T1)/(B(589,T)/B(589,T1)); TT=np.arange(3000,8000,5); q=r(TT); print('colour ratio %.3f-%.3f -> temperature of the second star %d to %d K (main star %d K)'%(a,b,TT[q>=a].min(),TT[q<=b].max(),T1))
