"""TOI-1036 b: mass from 23 public HARPS velocities (HARPS RVBank v2), period and transit time fixed by TESS.  python3 toi-1036b/fit.py [figure]   (30 s; the figure needs matplotlib)"""
import csv,sys; sys.path.insert(0,'code'); import numpy as np; from orbit import basis,grid
P,T0=3.779521254959044,2457000+2292.606770847394   # RAVEN (Lafarga et al. 2026), BJD
Ms,eMs=1.06,.05                                     # star, Suns: PASTA III (Sun et al. 2026) gives 1.060 (1.047 to 1.077); error raised to 5% for model differences
Rs,eRs=1.176,.059                                   # TESS Input Catalog, as RAVEN; PASTA III gives 1.08, but the dips last too long for that (see size-check/). Was 1.13 until 1 Jan 2027
k,ek=.0494,.0010                                    # planet/star radius ratio, measured by Avi Agola; RAVEN .0490, our own fit .0492
R=list(csv.DictReader(open('toi-1036b/harps_velocities.csv'))); f=lambda c:np.array([float(r[c]) for r in R]); t=f('BJD'); rng=np.random.default_rng(1036); J=np.geomspace(.1,30,60); D=1/365.25
def post(t,v,s,P=P,T0=T0,ecc=True,n=40000):
    """Exact sampling on a grid of eccentricity, orientation and extra scatter; K and the zero point solved exactly. Prior on e: Beta(1.03,13.6)-like, (1-e)^12.6."""
    E,W=grid(np.arange(0,.6,.02) if ecc else np.array([0.]),np.arange(0,360,8)); B=basis((t-T0)/P,E,W); L=[];K=[];S=[]
    for j in J:
        w=1/(s*s+j*j); b=B-(B@w)[:,None]/w.sum(); y=v-(v@w)/w.sum(); xx=(b*b)@w; q=(b*y)@w/xx; L.append(.5*q*q*xx-.5*np.log(xx)-.5*(y*y)@w+.5*np.log(w).sum()-.5*np.log(w.sum())+12.6*np.log(1-E[:,0])); K.append(q); S.append(xx**-.5)
    L=np.array(L); p=np.exp(L-L.max()).ravel(); a,i=np.divmod(rng.choice(p.size,n,p=p/p.sum()),len(E)); return np.array(K)[a,i]+rng.normal(size=n)*np.array(S)[a,i],E[i,0],W[i,0],J[a],L.max()
def mass(K,e): return K/28.4329*np.sqrt(1-e*e)*(P*D)**(1/3)*rng.normal(Ms,eMs,len(K))**(2/3)*317.83   # Earths; planet far lighter than star, seen edge-on
q=lambda x:'%.2f (%.2f to %.2f)'%tuple(np.percentile(x,[50,16,84]))
if __name__=='__main__':
    for lab,a,b in(('SERVAL velocities','RV_mlc_nzp','e_RV_mlc_nzp'),('ESO pipeline velocities','RV_drs_nzp','e_RV_drs_nzp')):
        for ecc in(False,True):
            K,e,w,j,_=post(t,f(a)-f(a).mean(),f(b),ecc=ecc); M=mass(K,e); r=rng.normal(k,ek,len(K))*rng.normal(Rs,eRs,len(K))*109.076
            print('%-24s %-9s K %s m/s   mass %s Earths   e < %.2f (95%%)   extra scatter %.1f m/s'%(lab,'eccentric' if ecc else 'circular',q(K),q(M),np.percentile(e,95),np.median(j)))
            if a=='RV_mlc_nzp' and ecc: print('   radius %s Earths, density %s g/cm3, K is %.1f times its error, chance K < 0: %.0e'%(q(r),q(M/r**3*5.514),K.mean()/K.std(),(K<0).mean()))
    v,s=f('RV_mlc_nzp'),f('e_RV_mlc_nzp'); half=np.argsort(t)
    for lab,i in(('first 10 nights',half[:10]),('next 10 nights',half[10:20]),('all but the 2021-22 season',half[:20]),('even nights',half[::2]),('odd nights',half[1::2])): K=post(t[i],v[i]-v[i].mean(),s[i],ecc=False)[0]; print('%-28s K %s m/s'%(lab,q(K)))
    lo=[np.median(post(np.delete(t,i),np.delete(v,i)-v.mean(),np.delete(s,i),ecc=False,n=4000)[0]) for i in range(len(t))]; print('leave one night out: K from %.1f to %.1f m/s'%(min(lo),max(lo)))
    def gain(P,T0): b=basis((t-T0)/P,np.zeros((1,1)),np.zeros((1,1)))[0]; w=1/(s*s+3.1**2); b=b-(b@w)/w.sum(); y=v-(v@w)/w.sum(); K=(b*y)@w/((b*b)@w); return max(K,0)**2*((b*b)@w)
    g0=gain(P,T0); G=np.array([gain(x,T0+rng.uniform(0,x)) for x in P*rng.choice(np.r_[np.linspace(.7,.97,2000),np.linspace(1.03,1.3,2000)],10000)]); print('wrong periods that fit as well: %d of 10,000'%(G>=g0).sum())
    fr=np.arange(1/60,.77,1/(np.ptp(t)*12)); c=[]
    for x in fr: A=np.c_[np.sin(2*np.pi*t*x),np.cos(2*np.pi*t*x),np.ones(len(t))]/np.hypot(s,3.1)[:,None]; c.append(np.linalg.lstsq(A,v/np.hypot(s,3.1),rcond=None)[1][0])
    print('blind search of %d periods from 1.3 to 60 days: best %.4f days (TESS: %.4f)'%(len(fr),1/fr[int(np.argmin(c))],P))
    if len(sys.argv)>1:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.edgecolor':'#c8c8c8','xtick.color':'#666','ytick.color':'#666','axes.labelcolor':'#666'}); K=post(t,v-v.mean(),s,ecc=False)[0]; w=1/(s*s+3.1**2); ph=((t-T0)/P)%1; m=-np.sin(2*np.pi*ph)*np.median(K); z=((v-m)*w).sum()/w.sum(); x=np.linspace(0,1,300)
        F,(a,b)=plt.subplots(1,2,figsize=(10,3.9),gridspec_kw=dict(width_ratios=[1.35,1])); a.fill_between(x,*[-np.sin(2*np.pi*x)*np.percentile(K,u) for u in(16,84)],color='#b6d5f8',lw=0,label='68% range of the fit'); a.plot(x,-np.sin(2*np.pi*x)*np.median(K),color='#191919',lw=1.4,label='best orbit'); a.errorbar(ph,v-z,np.hypot(s,3.1),fmt='o',ms=5.5,color='#257de0',mec='white',mew=.6,elinewidth=1,label='HARPS, 23 nights'); a.set_xlabel('orbit phase (0 = mid-transit)'); a.set_ylabel('velocity of the star, m/s'); a.legend(frameon=False,fontsize=8,loc='upper left'); a.set_ylim(-20,29); a.set_title('TOI-1036 b pulls its star by 11 m/s',loc='left',fontsize=10,weight='bold',color='#191919')
        b.plot(1/fr,c,color='#8a8a8a',lw=.7); b.set_xscale('log'); b.axvline(P,color='#f47230',lw=5,alpha=.3); b.set_xticks([2,3.78,10,30],['2','3.78','10','30']); b.minorticks_off(); b.set_xlabel('trial period, days'); b.set_ylabel('misfit (lower is better)'); b.set_title('A blind search finds the TESS period',loc='left',fontsize=10,weight='bold',color='#191919'); [y.spines[k].set_visible(False) for y in(a,b) for k in('top','right')]; F.tight_layout(w_pad=2.5); F.savefig('figures/toi1036b.png',dpi=170)
