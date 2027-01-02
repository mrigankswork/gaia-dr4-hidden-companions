"""HD 103559: how large can the star's 3.679-d circle on the sky be? Gaia DR4 single-visit positions. A heavy companion seen pole-on would move the star in a circle of 45 uas x 22.69/1 x m/(M+m) ... computed below"""
import sys,numpy as np; sys.path.insert(0,'.'); import ea; from scipy.optimize import minimize_scalar; D=2*np.pi; P=3.67913; plx=22.689; M1=.962; MJ=1/1047.5655
o=ea.load('5236196498362394112'); t=np.array([x[0]*365.25+x[6] for x in o]); psi=np.radians([x[1] for x in o]); pf=np.array([x[2] for x in o]); y=np.array([np.average(x[3],weights=1/x[4]**2) for x in o]); e=np.array([max(x[5],np.std(x[3])/np.sqrt(len(x[3]))) for x in o]); s,c=np.sin(psi),np.cos(psi); yr=t/365.25; B=np.c_[s,c,yr*s,yr*c,pf]
def fit(y,X=None):
    A=B if X is None else np.c_[B,X]; best=None
    for j in np.geomspace(.003,.5,60):
        W=1/np.sqrt(e*e+j*j); b=np.linalg.lstsq(A*W[:,None],y*W,rcond=None)[0]; r=(y-A@b)*W; H=np.linalg.slogdet((A*W[:,None]).T@(A*W[:,None]))[1]; L=-.5*(r@r)+np.log(W).sum()-.5*H
        if best is None or L>best[0]: best=(L,j,b,np.linalg.inv((A*W[:,None]).T@(A*W[:,None])))
    return best
m0=fit(y); print('visits',len(y),'span %.1f yr, parallax %.3f, extra scatter %.3f mas, median error %.3f mas'%(np.ptp(yr),m0[2][4],m0[1],np.median(e)))
amin=lambda m:1000*plx*((P/365.25)**2*(M1+m*MJ))**(1/3)*m*MJ/(M1+m*MJ)
def circ(P,sg): th=D*t/P; return np.c_[np.cos(th)*s+sg*np.sin(th)*c,-np.sin(th)*s+sg*np.cos(th)*c]
rng=np.random.default_rng(1)
for sg in(1,-1):
    L,j,b,C=fit(y,circ(P,sg)); a=1000*np.hypot(*b[5:]); d=1000*np.hypot(*(rng.multivariate_normal(b[5:],C[5:,5:],20000).T)); other=[1000*np.hypot(*fit(y,circ(p,sg))[2][5:]) for p in 1/(1/P+np.r_[-40:0,1:41]*.004)]; lim=np.quantile(d,.95); m=np.interp(lim,[amin(x) for x in np.arange(1,400)],np.arange(1,400)); print('sense %+d: circle %.0f uas (error %.0f), below %.0f uas (95 %%) = companion below %.0f Jupiter masses if pole-on; circles at 80 nearby periods: median %.0f, largest %.0f'%(sg,a,1000*np.sqrt(C[5,5]),lim,m,np.median(other),max(other)))
    inj=y+.5*0+circ(P,sg)@np.array([.0,amin(80)/1000]); L2,_,b2,_=fit(inj,circ(P,sg)); print('    planted 80-Jupiter-mass circle (%.0f uas) comes back as %.0f uas'%(amin(80),1000*np.hypot(*b2[5:])))
for m in(13,40,80,150): print('  %d MJ pole-on: circle %.0f uas, tilt needed %.2f deg, chance of such a tilt %.1e'%(m,amin(m),np.degrees(np.arcsin(.45/m*((M1+m*MJ)/M1)**(2/3))),1-np.cos(np.arcsin(.45/m*((M1+m*MJ)/M1)**(2/3)))))
