"""Draws figures/prediction_test.png (TIC 63940954) and figures/three_companions.png from data/. The black curves use the adopted K, eccentricity and orientation from check_eso.py and check_ground.py; only the zero points are fitted here. python3 code/figure.py"""
import csv,sys; sys.path.insert(0,'code'); import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from velocities import load; from orbit import basis,grid,Fit
INK,MUT,GRID,BLUE,ORANGE,BAND='#191919','#666666','#e6e6e6','#257de0','#f47230','#d5e5f9'
plt.rcParams.update({'font.size':10,'font.family':'sans-serif','axes.edgecolor':GRID,'axes.labelcolor':MUT,'xtick.color':MUT,'ytick.color':MUT,'text.color':INK})
S=[('63940954',15.478645,2459122.61436,.280,298,6.85,'15.48 days, 0.085 Suns'),('165795955',79.34338,2459521.47570,.466,187.5,4.86,'79.34 days, 0.091 Suns'),('199735531',31.308685,2458357.71631,.549,98,8.59,'31.31 days, 0.119 Suns')]
def ground(t):
    """time, velocity, error, group (1 = one zero point per survey)"""
    if t=='165795955': return np.array([(float(r['bjd_tdb']),float(r['velocity_km_s']),np.hypot(float(r['error_km_s']),.1),r['survey']=='APOGEE') for r in csv.DictReader(open('data/ground_rv_TIC165795955.csv'))])
    return np.array([(float(r['bjd_tdb']),float(r['velocity_km_s']),np.hypot(float(r['error_km_s']),.1),1) for r in csv.DictReader(open('data/eso_velocities.csv')) if r['target']=='TIC'+t])
def dips(t,a,step):
    R=list(csv.DictReader(open(f'data/dips_TIC{t}.csv'))); x=np.array([float(r['hours_from_mid']) for r in R]); y=100*(np.array([float(r['relative_flux']) for r in R])-1); b=np.round(x/step); m=np.array([(x[b==i].mean(),y[b==i].mean(),y[b==i].std()/np.sqrt((b==i).sum())) for i in np.unique(b) if (b==i).sum()>=4])
    a.plot(x,y,'.',ms=3,c='#b9b8b1',zorder=1); a.errorbar(m[:,0],m[:,1],m[:,2],fmt='o',ms=5.5,c=BLUE,mec='#ffffff',mew=.8,elinewidth=1.2,zorder=3); d=m[:,1].min(); a.set_ylim(1.75*d,-.75*d); a.set_xlabel('Hours from mid-dip'); return len({r['orbit_number'] for r in R})
def orbit(t,P,T0,e,w,K0,a,band=False):
    T,v,s=load(f'data/rv_TIC{t}.csv'); G=ground(t); TT=np.r_[T,G[:,0]]; VV=np.r_[v,G[:,1]]; SS=np.r_[s,G[:,2]]; A=np.c_[np.ones_like(TT),np.r_[0*T,G[:,3]]]/SS[:,None]; z,*_=np.linalg.lstsq(np.r_[A,[[0,2.]]],np.r_[(VV-K0*basis((TT-T0)/P,e,np.radians(w)))/SS,0],rcond=None); c=[z[0],K0,z[1]]; f=lambda x:((x-T0)/P+.5)%1-.5; q=np.linspace(-.5,.5,500)
    if band:
        E,W=grid(np.arange(0,.93,.02),np.arange(0,360,5)); F=Fit(T,v,s,P,T0,E,W); b=F.solve(); L=np.where(b['Kall']>0,np.exp((b['gain']-b['gain'].max())/2/b['scale'])/np.sqrt(b['xx']),0); rng=np.random.default_rng(11); k=rng.choice(len(L),4000,p=L/L.sum()); K=b['Kall'][k]+rng.normal(size=4000)*np.sqrt(b['scale']/b['xx'][k]); g=F.vm-K*(F.B*F.w).sum(1)[k]/F.sw+rng.normal(size=4000)*np.sqrt(b['scale']/F.sw); C=(g[:,None]+K[:,None]*basis(q[None,:],E,W)[k]); lo,hi=np.percentile(C,[16,84],0); a.fill_between(q,lo-c[0],hi-c[0],color=BAND,lw=0,zorder=1)
    a.plot(q,c[1]*basis(q,e,np.radians(w)),c=INK,lw=1.4,zorder=2); a.errorbar(f(T),v-c[0],s,fmt='o',ms=4.5,c=BLUE,mec='#ffffff',mew=.8,elinewidth=.8,alpha=.75 if band else 1,zorder=3); a.errorbar(f(G[:,0]),G[:,1]-c[0]-c[2]*G[:,3],G[:,2],fmt='D',ms=6.5,c=ORANGE,mec='#ffffff',mew=.8,elinewidth=1.2,zorder=5); a.axvline(0,c=MUT,lw=.8,ls=':'); lim=max(3*abs(c[1]),12); a.set_ylim(-lim,lim); a.set_xlabel('Fraction of an orbit after the dip'); out=int((abs(v-c[0])>lim).sum()); print(t,'K %.2f shift %.2f'%(c[1],c[2]),'off scale',out); return len(T),len(G),out
def finish(fig,axes,p):
    for a in np.ravel(axes): a.set_facecolor('#ffffff'); a.grid(color=GRID,lw=.6); a.set_axisbelow(True); [a.spines[z].set_visible(False) for z in('top','right')]
    fig.tight_layout(h_pad=2,w_pad=2.5); fig.savefig(p,dpi=130,facecolor='#ffffff'); plt.close(fig)
note=lambda a,s:a.text(0,1.02,s,transform=a.transAxes,fontsize=8.8,color=MUT); more=lambda o:f' {o} point{"s" if o>1 else ""} off scale.' if o else ''
t,P,T0,e,w,K0,_=S[0]; fig,ax=plt.subplots(1,2,figsize=(12.5,5),facecolor='#ffffff',gridspec_kw=dict(width_ratios=[1,1.45])); n=dips(t,ax[0],.5); note(ax[0],f'{n} dips seen by TESS. Grey: single points. Blue: averages.'); ax[0].set_ylabel('Change in brightness (%)'); ax[0].set_title('A planet-sized dip',loc='left',fontsize=12.5,pad=20)
g,m,o=orbit(t,P,T0,e,w,K0,ax[1],True); note(ax[1],f'Band: predicted from {g} Gaia visits (blue). Orange: {m} ESO spectra measured afterwards.'+more(o)); ax[1].set_ylabel('Star velocity (km/s)'); ax[1].set_title('A pull no planet can give',loc='left',fontsize=12.5,pad=20); finish(fig,ax,'figures/prediction_test.png')
fig,ax=plt.subplots(2,3,figsize=(13,7.4),facecolor='#ffffff')
for k,(t,P,T0,e,w,K0,lab) in enumerate(S): n=dips(t,ax[0,k],.3 if t=='199735531' else .5); ax[0,k].set_title(f'TIC {t}\n{lab}',loc='left',fontsize=11.5,pad=18); note(ax[0,k],f'{n} dips. Grey: single points. Blue: averages.'); g,m,o=orbit(t,P,T0,e,w,K0,ax[1,k]); note(ax[1,k],'Blue: Gaia. Orange: ground telescopes.'+more(o))
ax[0,0].set_ylabel('Change in brightness (%)'); ax[1,0].set_ylabel('Star velocity (km/s)'); finish(fig,ax,'figures/three_companions.png')
def sensitivity():
    """figures/sensitivity.png: share of made-up orbits that the scan finds (tables/injections.csv)"""
    R=list(csv.DictReader(open('tables/injections.csv'))); g=lambda k:np.array([float(r[k]) for r in R]); m,f,G=g('mass_mjup'),g('found'),g('gmag'); B=np.array([8,13,25,40,60,80,100,140,200,300]); fig,a=plt.subplots(figsize=(9,4.6),facecolor='#ffffff')
    for lab,s,c,dy in(('Brighter than 12',G<12,'#0b3a75',-4),('Magnitude 12 to 13',(G>=12)&(G<13),'#257de0',4),('Fainter than 13',G>=13,'#8dbaf0',0)):
        x,y,e=[],[],[]
        for p,q in zip(B,B[1:]): k=f[s&(m>=p)&(m<q)]; x.append((p*q)**.5); y.append(100*k.mean()); e.append(100*(max(k.mean()*(1-k.mean()),.25/len(k))/len(k))**.5); print(f'  {lab:20s} {p}-{q} Jupiters: {100*k.mean():.0f}% of {len(k)}')
        a.errorbar(x,y,e,c=c,lw=2,marker='o',ms=6,mec='#ffffff',mew=1,elinewidth=1.2); a.text(x[-1]*1.05,y[-1]+dy,lab,va='center',fontsize=9.5,color=INK)
    a.axvline(89,c=ORANGE,lw=1.4,ls='--'); a.text(87,97,'TIC 63940954',ha='right',va='top',fontsize=9.5,color=INK); a.set_xscale('log'); a.set_xticks([10,20,40,80,160,300],['10','20','40','80','160','300']); a.minorticks_off(); a.set_xlim(8,460); a.set_ylim(0,100); a.set_xlabel('Mass of the added companion (Jupiters)'); a.set_ylabel('Found by the scan (%)'); finish(fig,a,'figures/sensitivity.png')
sensitivity()
