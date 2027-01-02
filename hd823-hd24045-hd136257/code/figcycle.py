"""HD 823: planet curve against the star's own activity cycle"""
import numpy as np,pandas as pd; exec(open('resid823.py').read().split("fr=np.arange(")[0]); import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Helvetica Neue','font.size':10,'axes.edgecolor':'#9a9a96','axes.linewidth':.8}); ink,mut='#191919','#66655f'; BL,OR='#2a78d6','#eb6834'
M=pd.read_csv('activity823.csv'); gg=sorted(M.g.unique()); ZZ=np.array([(M.g==a)*1. for a in gg]).T; y=M.Ha6.values; ok=np.ones(len(y),bool)
for _ in range(4): b=np.linalg.lstsq(ZZ[ok],y[ok],rcond=None)[0]; r0=y-ZZ@b; ok=abs(r0)<4*1.4826*np.median(abs(r0[ok]))
w=1/M.g.map({a:1.4826*np.median(abs(r0[ok&(M.g==a)])) for a in gg}).values; tt=M.t.values-57000; P=2627.; X=np.c_[ZZ,np.cos(TAU*tt/P),np.sin(TAU*tt/P)]; b=np.linalg.lstsq(X[ok]*w[ok,None],y[ok]*w[ok],rcond=None)[0]
yr=lambda q:2000+(q-51545)/365.25; T=np.linspace(51900,61200,900); base=np.average(y[ok]); h=(y-ZZ@b[:-2])/base*100; L=(np.cos(TAU*(T-57000)/P)*b[-2]+np.sin(TAU*(T-57000)/P)*b[-1])/base*100
f,ax=plt.subplots(2,1,figsize=(8,5.6),dpi=200,sharex=True,layout='constrained',height_ratios=[1.15,1])
for a in ax: a.axhline(0,color='#d6d5d0',lw=1,zorder=0); a.tick_params(colors=mut,length=3); [a.spines[s].set_visible(False) for s in('top','right')]
c=(D.g!='H').values; ax[0].plot(yr(T),mod_(T) if 'mod_' in globals() else q[1]*kep(T,q[0],np.hypot(q[2],q[3]),np.arctan2(q[3],q[2]),q[4]),color=ink,lw=1.5,zorder=5); ax[0].errorbar(yr(t[c]),(v-B0@x)[c],D.e[c],fmt='o',ms=4,color=BL,mec='white',mew=.5,elinewidth=.7,alpha=.85)
ax[0].set_title('Speed of the star: one orbit in 14.7 years (planet)',loc='left',fontsize=11,fontweight='bold',color=ink); ax[0].set_ylabel('m/s',color=ink)
ax[1].plot(yr(T),L,color=ink,lw=1.5,zorder=5); ax[1].plot(yr(M.t[ok]),h[ok],'o',ms=3.2,color=OR,mec='white',mew=.3,alpha=.45)
M['yy']=np.floor(yr(M.t)+.5); g=M[ok].assign(h=h[ok]).groupby('yy').agg(t=('t','mean'),h=('h','median'),n=('h','size'),s=('h','std')); g=g[g.n>=3]; ax[1].errorbar(yr(g.t),g.h,1.25*g.s/np.sqrt(g.n),fmt='s',ms=6,color=OR,mec='white',mew=.7,elinewidth=1,zorder=6); ax[1].set_ylim(-14,16)
ax[1].set_title('Hydrogen line of the same star: a cycle of about 7.2 years (activity)',loc='left',fontsize=11,fontweight='bold',color=ink); ax[1].set_ylabel('Brightness of the line core (%)',color=ink); ax[1].set_xlabel('Year',color=ink); f.savefig('cycle.png'); print(g.round(2))
