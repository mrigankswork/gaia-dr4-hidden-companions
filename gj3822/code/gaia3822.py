"""Gaia single positions of GJ 3822: how tilted (heavy) may the 631-day orbit be? orbit from the speeds, tilt and node free"""
import numpy as np,ea; D=2*np.pi; AU=1.495978707e11; GM=1.32712440018e20; MJ=1/1047.5655; J0=2457936.875; rng=np.random.default_rng(0)
o=ea.load('1229977414080680192'); ta=np.array([x[0]*365.25+x[6] for x in o]); psi=np.radians([x[1] for x in o]); pf=np.array([x[2] for x in o]); y=np.array([np.average(x[3],weights=1/x[4]**2) for x in o]); e0=np.array([max(x[5],np.std(x[3])/np.sqrt(len(x[3]))) for x in o]); yr=ta/365.25; sp,cp=np.sin(psi),np.cos(psi); A=np.c_[sp,cp,yr*sp,yr*cp,pf]
def fit(M,y,s): W=1/s; b=np.linalg.lstsq(M*W[:,None],y*W,rcond=None)[0]; r=y-M@b; return b,r
s=np.hypot(e0,.05)
for _ in range(60):
    b,r=fit(A,y,s); f=((r/s)**2).sum()/(len(y)-5); j2=max(s[0]**2-e0[0]**2,1e-6)*f**.8; s=np.sqrt(e0**2+j2)
print('visits',len(y),'span %.1f yr'%np.ptp(yr),'parallax %.3f'%b[4],'rms %.3f mas, error per visit %.3f, extra %.3f'%(r.std(),np.median(e0),np.sqrt(j2)))
per=-2*1.0227e-9*(-8.1)*b[4]*b[2:4]; y=y-(per[0]*sp+per[1]*cp)*yr**2/2; c0=((fit(A,y,s)[1]/s)**2).sum()
C=np.load('../hunt5/me/gp_1.npy')[:,:5]; C=C[rng.choice(len(C),60)]; Ms=.60; plx=b[4]
def kep(M,e):
    M=(M+np.pi)%D-np.pi; E=M+e*np.sin(M)
    for _ in range(15): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
inc=np.radians([1.5,2,3,4,5,6,8,10,12,15,20,25,30,40,50,60,75,90]); nod=np.radians(np.arange(0,360,10)); R=np.zeros((2,len(inc))); mass=np.zeros(len(inc)); L=[]
W=1/s; Q=np.linalg.qr(A*W[:,None])[0]; yy=y*W; yy=yy-Q@(Q.T@yy)
for c in C:
    P=np.exp(c[0]); e=c[1]**2+c[2]**2; w=np.arctan2(c[2],c[1]); K=c[4]; E=kep(D*(((ta+J0-2400000-57000)/P-c[3])%1),e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); cw,sw=np.cos(w),np.sin(w); row=[]
    for i in inc:
        f=K*P*86400*np.sqrt(1-e*e)/D/np.sin(i); m=1e-3
        for _ in range(60): a=((P*86400)**2*GM*(Ms+m)/(4*np.pi**2))**(1/3); m=f/a*(Ms+m)
        al=f/AU*plx; 
        for sg in(1,-1):
            ci=sg*np.cos(i); cO,sO=np.cos(nod)[:,None],np.sin(nod)[:,None]; N=al*((cw*cO-sw*sO*ci)*X+(-sw*cO-cw*sO*ci)*Y); Ea=al*((cw*sO+sw*cO*ci)*X+(-sw*sO+cw*cO*ci)*Y); M=(Ea*sp+N*cp)*W; M=M-(M@Q)@Q.T; row.append(((yy-M)**2).sum(1)-c0)
        mass[np.argmin(abs(inc-i))]+=m/MJ/len(C); R[0,np.argmin(abs(inc-i))]+=al/len(C)
    L.append(np.array(row).reshape(len(inc),2,-1))
L=np.array(L); pr=np.exp(-.5*(L-L.min())); best=L.min(axis=(0,2,3)); mk=pr.mean(axis=(0,2,3))
for i,m,al,bb,k in zip(np.degrees(inc),mass,R[0],best,mk): print('tilt %5.1f  mass %.2f MJ (%.0f Earths)  wobble %.3f mas  best chi2 change %.1f  mean likelihood %.3g'%(i,m,m*317.83,al,bb,k))
g=np.radians(np.linspace(1.5,90,2000)); p=np.interp(g,inc,mk)*np.sin(g); p/=p.sum(); mg=np.interp(g,inc,mass); cdf=np.cumsum(p); i3=g[np.searchsorted(cdf,.003)]; i5=g[np.searchsorted(cdf,.05)]; print('with random tilts as starting point: mass below %.2f MJ at 95 %%, below %.2f MJ at 99.7 %%'%(np.interp(i5,inc,mass),np.interp(i3,inc,mass)))
# injection: would Gaia see a heavier companion?
for it in(3,5,10,20):
    i=np.radians(it); k=np.argmin(abs(inc-i)); c=np.median(C,0); det=[]
    for _ in range(40):
        c=C[rng.integers(len(C))]; P=np.exp(c[0]); e=c[1]**2+c[2]**2; w=np.arctan2(c[2],c[1]); E=kep(D*(((ta+J0-2400000-57000)/P-c[3])%1),e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); O=rng.uniform(0,D); ci=np.cos(i); al=R[0,k]; cw,sw,cO,sO=np.cos(w),np.sin(w),np.cos(O),np.sin(O); N=al*((cw*cO-sw*sO*ci)*X+(-sw*cO-cw*sO*ci)*Y); Ea=al*((cw*sO+sw*cO*ci)*X+(-sw*sO+cw*cO*ci)*Y); z=rng.normal(size=len(y))+(Ea*sp+N*cp)*W; z=z-Q@(Q.T@z); M=np.c_[X*sp,X*cp,Y*sp,Y*cp]*W[:,None]; M=M-Q@(Q.T@M); bb=np.linalg.lstsq(M,z,rcond=None)[0]; det.append((z**2).sum()-((z-M@bb)**2).sum())
    print('injected tilt %d deg (%.2f MJ): median chi2 gain %.0f, share above 25: %.2f'%(it,mass[k],np.median(det),np.mean(np.array(det)>25)))
c=np.median(C,0); P=np.exp(c[0]); e=c[1]**2+c[2]**2; E=kep(D*(((ta+J0-2400000-57000)/P-c[3])%1),e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); M=np.c_[X*sp,X*cp,Y*sp,Y*cp]*W[:,None]; M=M-Q@(Q.T@M); bb=np.linalg.lstsq(M,yy,rcond=None)[0]; print('real data: free wobble at 631 d, chi2 gain %.1f for 4 numbers'%(c0-((yy-M@bb)**2).sum()))
