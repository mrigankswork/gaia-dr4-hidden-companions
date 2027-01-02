import sys; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); import numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from jfit import *
plt.rcParams.update({'font.family':'Helvetica Neue','font.size':9.5,'axes.edgecolor':'#9a9a96','axes.linewidth':.8}); ink,mut='#191919','#66655f'; B,O,G='#2a78d6','#eb6834','#1d9a6c'
yr=lambda t:2000+(t-2451545)/365.25
def sysm(star,src,hip,M,tag,nc,vr,**k):
    F=make(star,src,hip,M,.05,nc,[],vr,**k); os.remove(f'rv/clean_X{star}_{os.getpid()}.csv'); z=np.load(f'exo/out/j_{star}_{tag}_1.npz'); c,l=z['c'],z['l']; x=c[[l.argmax()]]; rv=F.resid(x)[0][0]; jit=np.exp(x[0,7*nc+1:7*nc+1+F.nj]); e=np.hypot(F.e,jit[F.iu]); r=rv.copy()
    for g in F.U: m=F.g==g; r[m]-=np.average(rv[m],weights=1/e[m]**2)
    return F,x,r,e
f,ax=plt.subplots(2,2,figsize=(10,7),dpi=200,layout='constrained'); nm={'C':('CORALIE',B,'o'),'H':('HARPS',O,'s')}
def pts(a,x,y,e,g,leg=True,sz=4.2,al=.8):
    for q in('C','H'):
        m=np.array([s[0]==q for s in g]); 
        if m.any(): a.errorbar(x[m],y[m],e[m],fmt=nm[q][2],ms=sz,color=nm[q][1],mec='white',mew=.5,elinewidth=.7,alpha=al,zorder=3 if q=='C' else 4,label=nm[q][0] if leg else None)
# HD 823
F,x,r,e=sysm('HD823','2319816363189763456',1003,.87,'all',1,16.4); k=F.g!='N'; E=F.el(x,0); tt=np.linspace(2451700,2461300,800); a=ax[0,0]; a.axhline(0,color='#d6d5d0',lw=1,zorder=0); a.plot(yr(tt),F.rv(E,tt)[0],color=ink,lw=1.6,zorder=5); pts(a,yr(F.t[k]),(r+F.rv(E,F.t)[0])[k],e[k],F.g[k]); a.set_title('HD 823 b: 14.7 years, 2.1 Jupiter masses',loc='left',fontsize=11,fontweight='bold',color=ink); a.legend(loc='upper left',frameon=False,ncol=2,fontsize=9,handletextpad=.2)
# HD 24045
F,x,r,e=sysm('HD24045','5107292160254970368',17852,.84,'all',1,2.7); E=F.el(x,0); P=E[0][0]; ph=lambda T:((T-J0-E[3][0])/P+.5)%1; a=ax[0,1]; a.axhline(0,color='#d6d5d0',lw=1,zorder=0); pp=np.linspace(0,2,500); a.plot(pp,F.rv(E,J0+E[3][0]+(pp-.5)*P)[0],color=ink,lw=1.6,zorder=5); y=r+F.rv(E,F.t)[0]
for s in(0,1): pts(a,ph(F.t)+s,y,e,F.g,leg=False)
a.set_title('HD 24045 b: 4.0 years, 1.1 Jupiter masses',loc='left',fontsize=11,fontweight='bold',color=ink); a.set_xlim(0,2)
# HD 136257
F,x,r,e=sysm('HD136257c','6321098468414040064',75038,1.10,'zp',2,31.4,Pin=416,Pmin=900); E0,E1=F.el(x,0),F.el(x,1); tt=np.linspace(2453000,2460800,1500); a=ax[1,0]; a.axhline(0,color='#d6d5d0',lw=1,zorder=0); a.plot(yr(tt),F.rv(E1,tt)[0]+F.rv(E0,tt)[0],color='#a9a8a2',lw=.9,zorder=1); a.plot(yr(tt),F.rv(E1,tt)[0],color=ink,lw=1.6,zorder=5); pts(a,yr(F.t),r+F.rv(E1,F.t)[0]+F.rv(E0,F.t)[0],e,F.g,leg=False); a.set_title('HD 136257 c: about 19 years, 5.6 Jupiter masses',loc='left',fontsize=11,fontweight='bold',color=ink); a.text(.03,.05,'black: outer planet alone, grey: both planets',transform=a.transAxes,fontsize=8.5,color=mut)
P=E0[0][0]; a=ax[1,1]; a.axhline(0,color='#d6d5d0',lw=1,zorder=0); ph=lambda T:((T-J0-E0[3][0])/P+.5)%1; a.plot(pp,F.rv(E0,J0+E0[3][0]+(pp-.5)*P)[0],color=ink,lw=1.6,zorder=5); y=r+F.rv(E0,F.t)[0]
for s in(0,1): pts(a,ph(F.t)+s,y,e,F.g,leg=False)
a.set_title('HD 136257 b: 415 days, about 1.2 Jupiter masses',loc='left',fontsize=11,fontweight='bold',color=ink); a.set_xlim(0,2)
for a in ax.ravel():
    a.tick_params(colors=mut,length=3); a.set_ylabel('Speed of the star (m/s)',color=ink)
    for s in('top','right'): a.spines[s].set_visible(False)
ax[0,0].set_xlabel('Year',color=ink); ax[1,0].set_xlabel('Year',color=ink); ax[0,1].set_xlabel('Orbits (1,463 days each, shown twice)',color=ink); ax[1,1].set_xlabel('Orbits (415 days each, shown twice; outer planet removed)',color=ink); f.savefig('exo/planets.png')
