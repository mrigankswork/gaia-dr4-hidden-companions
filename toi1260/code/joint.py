"""joint fit of TOI-1260's outer orbit: Gaia single-visit positions + Keck night speeds + HARPS-N 2020. usage: joint.py MODE vMar vMay vJun sMar sMay sJun ; MODE in G (Gaia only), GK, GH, GKH. numbers in m/s, inner planets already removed"""
import sys,os,re,numpy as np
mode=sys.argv[1]; kv=np.array([float(x) for x in sys.argv[2:5]]) if len(sys.argv)>4 else np.zeros(3); ks=np.array([float(x) for x in sys.argv[5:8]]) if len(sys.argv)>7 else np.full(3,8.); kt=np.array([60741.35,60813.3,60855.27]); use=np.isfinite(kv)&(ks<900)
P_=np.genfromtxt('../data/gaia-positions.csv',delimiter=',',names=True)
t=(P_['day']+60700-57936.375)/365.25; psi=np.radians(P_['scan_angle_deg']); pf=P_['parallax_factor']; y=P_['along_scan_mas']; e=P_['err_mas']; s,c=np.sin(psi),np.cos(psi); B=np.c_[s,c,pf,s*t,c*t]
W=1/e; r=y-B@np.linalg.lstsq(B*W[:,None],y*W,rcond=None)[0]; ok=abs(r)<5*1.48*np.median(abs(r)); t,y,e,B,s,c=[x[ok] for x in(t,y,e,B,s,c)]
J=float(os.environ.get('JIT','0.04')); sg=np.hypot(e,J); Bl=B[:,[0,1,3,4]]/sg[:,None]; Q=np.linalg.qr(Bl)[0]; pfw=B[:,2]/sg; proj=lambda Z:Z-(Z@Q)@Q.T; yw=proj((y/sg)[None])[0]; pw=proj(pfw[None])[0]; MJ0=57936.375
# HARPS-N
d=np.array([[float(x) for x in l.replace('\\\\','').split('&')[:3]] for l in open(os.environ.get('HARPSN','all_rv.tex')) if re.match(r'^\s*\d{4}\.\d+',l)]); ht=d[:,0]+56999.5; hv=d[:,1]; he=d[:,2]; dt=ht[:,None]-ht[None]; am,lam,gam,pr,jt=[float(x) for x in os.environ.get('GP','7,60,1,32,2').split(',')]; Cv=am**2*np.exp(-dt**2/(2*lam**2)-gam*np.sin(np.pi*dt/pr)**2)+np.diag(he**2+jt**2); BH=np.c_[np.ones(len(ht)),*[f(2*np.pi*ht/p) for p in(3.12748,7.49325,16.6082) for f in(np.sin,np.cos)]]; PR=np.diag(np.r_[1e-8,np.full(6,1/6.**2)]); K_=np.linalg.inv(Cv); HM=K_-K_@BH@np.linalg.solve(BH.T@K_@BH+PR,BH.T@K_)
def kep(M,ec):
    M=(M+np.pi)%(2*np.pi)-np.pi; E=M+ec*np.sin(M)
    for _ in range(12): E=E-(E-ec*np.sin(E)-M)/(1-ec*np.cos(E))
    return E
def rv(T,lP,ec,ph,a,ci,om,plx):
    Pd=np.exp(lP)[:,None]; ec=ec[:,None]; E=kep(2*np.pi*(T[None]-MJ0)/Pd-ph[:,None],ec); nu=2*np.arctan2(np.sqrt(1+ec)*np.sin(E/2),np.sqrt(1-ec)*np.cos(E/2)); K=2*np.pi*(a/plx)*1.495979e11/(np.exp(lP)*86400)*np.sqrt(1-ci**2)/np.sqrt(1-ec[:,0]**2); return K[:,None]*(np.cos(nu+om[:,None])+ec*np.cos(om)[:,None]),K
def lnp(X):
    lP,h,k,ph,la,ci,Om,plx=X.T; ec=h*h+k*k; bad=(ec>.9)|(lP<np.log(200))|(lP>np.log(6000))|(abs(ci)>1)|(la<np.log(1e-3))|(la>np.log(3)); ec=np.minimum(ec,.9); ci=np.clip(ci,-.99999,.99999); om=np.arctan2(k,h); a=np.exp(la)
    E=kep(2*np.pi*(t[None]*365.25)/np.exp(lP)[:,None]-ph[:,None],ec[:,None]); x=np.cos(E)-ec[:,None]; z=np.sqrt(1-ec**2)[:,None]*np.sin(E); co,so,cO,sO=np.cos(om),np.sin(om),np.cos(Om),np.sin(Om); A_=a*(co*cO-so*sO*ci); B_=a*(co*sO+so*cO*ci); F_=a*(-so*cO-co*sO*ci); G_=a*(-so*sO+co*cO*ci)
    m=((A_[:,None]*x+F_[:,None]*z)*c+(B_[:,None]*x+G_[:,None]*z)*s)/sg; R=yw-proj(m)-plx[:,None]*pw; L=-.5*(R**2).sum(1)
    if 'K' in mode: v,_=rv(kt[use],lP,ec,ph,a,ci,om,plx); w=1/ks[use]**2; q=kv[use]-v; q=q-((q*w).sum(1)/w.sum())[:,None]; L=L-.5*(q*q*w).sum(1)
    if 'H' in mode: v,_=rv(ht,lP,ec,ph,a,ci,om,plx); q=hv-v; L=L-.5*np.einsum('ij,jk,ik->i',q,HM,q)
    L=L+2.03*np.log(1-ec)   # eccentricity weight beta(0.867,3.03); flat in lnP, ln a, cos i
    L[bad|~np.isfinite(L)]=-np.inf; return L
rng=np.random.default_rng(int(os.environ.get('SEED','1'))); O=np.loadtxt('../data/gaia-draws.csv',delimiter=',',skiprows=1); nw=240; k=rng.integers(0,len(O),nw); g=O[k]; sgn=rng.choice([1,-1],nw)
# start from Gaia-only draws, both signs (om+pi, Om+pi); recover Om by a quick scan
om=g[:,5]+np.where(sgn<0,np.pi,0); X=np.c_[np.log(g[:,0]),np.sqrt(g[:,1])*np.cos(om),np.sqrt(g[:,1])*np.sin(om),g[:,2],np.log(g[:,3]),np.cos(np.radians(g[:,4])),np.zeros(nw),g[:,6]]; best=np.full(nw,-np.inf); bo=np.zeros(nw); md=mode; mode='G'
for a in np.linspace(0,2*np.pi,61)[:-1]: X[:,6]=a; l=lnp(X); i=l>best; best[i]=l[i]; bo[i]=a
X[:,6]=bo; mode=md; L=lnp(X); NS=int(os.environ.get('NS','6000')); keep=[]; acc=0
def flip(Y): Z=Y.copy(); Z[:,1]*=-1; Z[:,2]*=-1; Z[:,6]+=np.pi; return Z
for it in range(NS):
    for h_ in(0,1):
        S_=np.arange(h_,nw,2); T_=np.arange(1-h_,nw,2); u=rng.random()
        if u<.45: z=((rng.random(len(S_))*(np.sqrt(2)-1/np.sqrt(2))+1/np.sqrt(2)))**2; Y=X[rng.choice(T_,len(S_))]; Y=Y+z[:,None]*(X[S_]-Y); lq=7*np.log(z)
        elif u<.9: a_,b_=X[rng.choice(T_,len(S_))],X[rng.choice(T_,len(S_))]; f=1. if rng.random()<.1 else .6*rng.random()+.1; Y=X[S_]+f*(a_-b_)+rng.normal(size=(len(S_),8))*1e-5; lq=0
        else: Y=flip(X[S_]); lq=0
        l=lnp(Y); a_=np.log(rng.random(len(S_)))<l-L[S_]+lq; X[S_[a_]]=Y[a_]; L[S_[a_]]=l[a_]; acc+=a_.mean()/2
    if it>NS//3 and it%10==0: keep.append(np.c_[X,L])
Z=np.concatenate(keep); lP,h,k_,ph,la,ci,Om,plx,LL=Z.T; ec=h*h+k_*k_; om=np.arctan2(k_,h); v,K=rv(np.r_[kt,58858.,59010.],lP,ec,ph,np.exp(la),ci,om,plx)
Ms=.67; mr=np.exp(la)/plx; PY=np.exp(lP)/365.25; m=mr*(Ms**(2/3))/PY**(2/3)   # a1=a_rel*m/(M+m)
for _ in range(20): m=mr*((Ms+m)**2)**(1/3)/PY**(2/3)
q=lambda x:np.percentile(x,[2.5,16,50,84,97.5]); print(mode,'acc %.2f'%(acc/NS),'best lnL %.1f'%LL.max(),'draws',len(Z)); 
for nm,x in(('P days',np.exp(lP)),('e',ec),('a0 mas',np.exp(la)),('inc',np.degrees(np.arccos(ci))),('K m/s',K),('mass MJup',m*1047.57),('May-Mar',v[:,1]-v[:,0]),('Jun-Mar',v[:,2]-v[:,0]),('omega',np.degrees(om)%360),('parallax',plx)): print('  %-10s'%nm,' '.join('%9.3f'%z for z in q(x)))
np.savez(f'joint_{mode}.npz',Z=Z,K=K,m=m*1047.57)
