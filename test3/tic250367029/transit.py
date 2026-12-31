"""Joint shape of the dips in sectors 11, 38, 65 (TARS) and 103 (QLP raw flux), with the eccentric orbit from the velocities. python3 transit.py SEED STEPS [sectors]"""
import sys,numpy as np; from dips import load,binned; rng=np.random.default_rng(int(sys.argv[1])); NS=int(sys.argv[2]); USE=sys.argv[3].split(',') if len(sys.argv)>3 else ['0011','0038','0065','0103']
MID={'0011':1618.53,'0038':2354.76,'0065':3091.02,'0103':4154.46}; EXP={'0011':30,'0038':10,'0065':200/60,'0103':200/60}; S=[]
for s in USE:
    q=f'lc/hlsp_tars_tess_ffi_s{s}-0000000250367029_tess_v01_lc.fits' if s!='0103' else 'lc/hlsp_qlp_tess_ffi_s0103-0000000250367029_tess_v01_llc.fits'; t,f,raw=load(q); f=raw if s=='0103' else f; m=abs(t-MID[s])<1.0; t,f=t[m],f[m]
    if EXP[s]<9: t,f,c=binned(t,f,10/1440); f,t=f[c>1],t[c>1]
    o=abs(t-MID[s])>.3; r=f-np.polyval(np.polyfit(t[o]-MID[s],f[o],2),t-MID[s]); sg=1.4826*np.median(abs(r[o]-np.median(r[o]))); k=(abs(r)<6*sg)|~o; S.append((s,t[k],f[k],sg,max(EXP[s],10 if EXP[s]<9 else 0)/1440))
g=np.arange(300)+.5; r_=np.sqrt(g/300); th=np.pi*(1+5**.5)*g; dx,dy=r_*np.cos(th),r_*np.sin(th); D=np.load('post_v.npy')[:, :4]; Dm=D.mean(0)
def sky(t,P,Tc,e,w,aR,b):
    f0=np.pi/2-w; E0=2*np.arctan2(np.sqrt(1-e)*np.sin(f0/2),np.sqrt(1+e)*np.cos(f0/2)); m=2*np.pi*(t-Tc)/P+E0-e*np.sin(E0); m=(m+np.pi)%(2*np.pi)-np.pi; x=m+e*np.sin(m)
    for _ in range(12): x=x-(x-e*np.sin(x)-m)/(1-e*np.cos(x))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(x/2),np.sqrt(1-e)*np.cos(x/2)); R=aR*(1-e*e)/(1+e*np.cos(f)); rc=aR*(1-e*e)/(1+e*np.sin(w)); return -R*np.cos(f+w),R*np.sin(f+w)*b/rc
def model(t,P,Tc,e,w,aR,b,k,u1,u2,ex):
    out=np.zeros(len(t))
    for d in np.linspace(-.4,.4,5)*ex:
        X,Y=sky(t+d,P,Tc,e,w,aR,b); R=np.hypot(X[:,None]+k*dx,Y[:,None]+k*dy); mu=np.sqrt(np.clip(1-R*R,0,1)); out+=np.where(R<1,1-u1*(1-mu)-u2*(1-mu)**2,0).mean(1)
    return 1-k*k*out/5/(1-u1/3-u2/6)
def lp(p,full=False):
    P,T0,k,b,la,u1,u2,j=p; aR=np.exp(la)
    if not(0<k<.2 and 0<=b<1.05 and 5<aR<80 and 0<u1<1 and 0<u2<.8 and .5<j<4): return -np.inf
    L=-.5*((u1-.30)/.1)**2-.5*((u2-.28)/.1)**2; out=[]
    for s,t,f,sg,ex in S:
        n=round((MID[s]-T0)/P); Tc=T0+n*P; y=np.ones(len(t)); q=abs(t-Tc)<.45; y[q]=model(t[q],P,Tc,Dm[2],Dm[3],aR,b,k,u1,u2,ex); x=t-MID[s]; A=np.c_[y,x,x*x]; c=np.linalg.lstsq(A,f,rcond=None)[0]; r=(f-A@c)/(sg*j); L-=.5*(r*r).sum()+len(t)*np.log(j); out.append((s,t-Tc,(f-A[:,1:]@c[1:])/c[0],y,sg))
    return out if full else L
W=20; Z=np.array([[27.2687+rng.normal()*1e-3,3091.02+rng.normal()*.005,rng.normal(.059,.002),rng.uniform(.05,.7),np.log(rng.normal(22,2)),rng.normal(.3,.05),rng.normal(.28,.05),rng.uniform(1,1.4)] for _ in range(W)]); L=np.array([lp(z) for z in Z]); keep=[]; nd=Z.shape[1]
for it in range(NS):
    for h in(0,1):
        for i in range(h,W,2):
            o=Z[rng.choice(np.arange(1-h,W,2))]; z=(1+rng.random())**2/2; q=o+z*(Z[i]-o); l=lp(q)
            if np.log(rng.random())<(nd-1)*np.log(z)+l-L[i]: Z[i],L[i]=q,l
    if it>NS*.4: keep.append(np.c_[Z,L].copy())
K=np.array(keep); np.save(f"tr_{'_'.join(USE)}_{sys.argv[1]}.npy",K); K=K.reshape(-1,nd+1); q=lambda x:'%.5f (+%.5f -%.5f)'%(np.median(x),np.percentile(x,84.1)-np.median(x),np.median(x)-np.percentile(x,15.9))
if sys.argv[1]=='1': [print(n,q(K[:,i])) for i,n in enumerate(['P','T0','k','b','ln a/R','u1','u2','jit'])]
