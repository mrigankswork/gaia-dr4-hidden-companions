"""Draws figures/hd108236.png from the files in this folder.   python3 hd108236/figure.py"""
import os,sys,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from fit import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':['Helvetica','Arial','DejaVu Sans'],'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#999','xtick.color':'#666','ytick.color':'#666','text.color':'#191919','axes.labelcolor':'#444'})
d=join(harps(),espresso(),pfs()); t,v,s,b=d; o=fit(d); I=np.array([x[0] for x in b]); U=['E','H','P']; j=np.array([o['q'][U.index(i)] for i in I]); N=np.diag(s*s+j*j); m=np.r_[np.linalg.solve(o['A'].T@np.linalg.solve(o['C'],o['A']),o['A'].T@np.linalg.solve(o['C'],v))]; r=v-o['A']@m; res=r-(o['C']-N)@np.linalg.solve(o['C'],r); w=1/np.diag(N)
fig,ax=plt.subplots(1,3,figsize=(14,4.5),gridspec_kw=dict(width_ratios=[1,1,1.05])); TEL=(('H','HARPS','#257de0','o'),('E','ESPRESSO','#f47230','s'),('P','Magellan PFS (Teske 2021)','#00b894','^'))
for a,i,ttl in ((ax[0],0,'Planet b, 3.80-day orbit'),(ax[1],1,'Planet c, 6.20-day orbit')):
    n,P,T=PL[i]; ph=((t-T)/P+.5)%1-.5; y=res+o['K'][i]*wave(t,P,T); a.plot(ph,y,'.',ms=3.5,c='#bbb',zorder=1); q=np.linspace(-.5,.5,200); a.plot(q,-o['K'][i]*np.sin(2*np.pi*q),c='#191919',lw=2,zorder=2)
    for c,lab,col,mk in TEL:
        for lo in np.arange(6)/6-.5:
            k=(I==c)&(ph>=lo)&(ph<lo+1/6)
            if k.sum()>1: a.errorbar(np.average(ph[k],weights=w[k]),np.average(y[k],weights=w[k]),max(w[k].sum()**-.5,y[k].std(ddof=1)/k.sum()**.5),fmt=mk,ms=8,c=col,mec='w',mew=1.2,elinewidth=2,zorder=3,label=lab if lo==-.5 else None)
    a.set(ylim=(-6.5,6.5),xlim=(-.5,.5),xlabel='fraction of an orbit after the transit',title=ttl); a.title.set_weight('bold'); a.grid(axis='y',c='#eee'); a.set_axisbelow(True)
ax[0].set_ylabel('speed of the star, m/s'); ax[0].legend(frameon=False,fontsize=9.5,loc='upper right')
a=ax[2]; q=np.linspace(1,12,200); a.plot(q,q**(1/3.7),c='#777',lw=1.5); a.plot(q,1.07*q**(1/3.7),c='#777',lw=1.5,ls='--'); a.text(7.6,1.58,'Earth-like rock and iron',color='#666',fontsize=10); a.text(8.0,2.02,'pure rock',color='#666',fontsize=10)
for n,M,eM,Rr,eR,dx,dy in (('b',4.67,.40,1.587,.028,.0,-.17),('c',4.78,.62,2.122,.025,.0,.09)): a.errorbar(M,Rr,eR,eM,fmt='o',ms=11,c='#257de0',mec='w',mew=1.5,elinewidth=2); a.text(M+dx,Rr+dy,n,weight='bold',ha='center',fontsize=13)
for M,Rr,n in ((1,1,'Earth'),): a.plot(M,Rr,'o',ms=8,c='#999'); a.text(M+.25,Rr-.05,n,color='#666',fontsize=10)
a.set(xlabel='mass, Earths',ylabel='radius, Earths',xlim=(0,12),ylim=(.8,2.6),title='Same mass, different size'); a.title.set_weight('bold'); a.grid(c='#eee'); a.set_axisbelow(True)
fig.tight_layout(w_pad=2.5); fig.savefig(os.path.join(HERE,'..','figures','hd108236.png'),dpi=150)
