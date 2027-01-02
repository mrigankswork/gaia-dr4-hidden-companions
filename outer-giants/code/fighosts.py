import sys; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); import numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from jfit import *
plt.rcParams.update({'font.family':'Helvetica Neue','font.size':9.5,'axes.edgecolor':'#9a9a96','axes.linewidth':.8}); ink,mut='#191919','#66655f'; B,O='#2a78d6','#eb6834'; yr=lambda t:2000+(t-2451545)/365.25; nm={'C':('CORALIE',B,'o'),'H':('HARPS',O,'s')}; SD={'C98':10.,'C07':7.,'C14':10.,'C24':12.}
f,ax=plt.subplots(1,3,figsize=(11.5,3.7),dpi=200,layout='constrained')
for a,(star,src,hip,M,tag,vr,Pin,sdh,t) in zip(ax,[('HD216770p','6610107504955838336',113238,.90,'twoF',0,116.05,42.,'HD 216770 c: about 4.5 Jupiters'),('HD128356p','6223838830917236224',71481,.77,'two',0,290.7,3.,'HD 128356 c: about 3 Jupiters'),('HD44219p','3001428566419966592',30114,1.08,'two',-12.19,472.8,3.,'HD 44219 c: about 4.8 Jupiters')]):
    F=make(star,src,hip,M,.05,2,[],vr,Pin=Pin,Pmin=1500.); os.remove(f'rv/clean_X{star}_{os.getpid()}.csv'); z=np.load(f'exo/out/j2_{star}_{tag}_1.npz'); c,l=z['c'],z['l']; C=np.array([g[0]=='C' for g in F.g]); v=F.v.astype(float).copy()
    for m in(C,~C):
        if m.any(): v[m]-=np.median(v[m])
    F.v=v; G=(F.g[:,None]==F.U[None]).astype(float); co=[m.astype(float) for m in(C,~C) if m.any()]; Bv=np.c_[G,np.array(co).T]; Sv=np.r_[[SD[u] if u[0]=='C' else sdh/2**.5 for u in F.U],[1000.]*len(co)]
    i=l.argmax(); x=c[[i]]; rv=F.resid(x)[0][0]; e=np.hypot(F.e,np.exp(x[0,15:15+F.nj])[F.iu]); w=1/e**2; r=rv-Bv@np.linalg.solve(Bv.T@(Bv*w[:,None])+np.diag(1/Sv**2),Bv.T@(w*rv)); Ec=F.el(x,1); y=r+F.rv(Ec,F.t)[0]
    tt=np.linspace(F.t.min()-400,F.t.max()+1500,500); rng=np.random.default_rng(3); a.axhline(0,color='#d6d5d0',lw=1,zorder=0)
    for k in rng.choice(len(c),40): 
        q=F.rv(F.el(c[[k]],1),tt)[0]; 
        if c[k,7]<20: o=F.rv(F.el(c[[k]],1),F.t)[0]-F.rv(Ec,F.t)[0]; a.plot(yr(tt),q-np.average(o,weights=w),color='#c9c8c2',lw=.6,alpha=.5,zorder=1)
    a.plot(yr(tt),F.rv(Ec,tt)[0],color=ink,lw=1.6,zorder=5)
    for q in('C','H'):
        m=np.array([s[0]==q for s in F.g])
        if m.any(): a.errorbar(yr(F.t[m]),y[m],e[m],fmt=nm[q][2],ms=4,color=nm[q][1],mec='white',mew=.5,elinewidth=.6,alpha=.8,zorder=3 if q=='C' else 4,label=nm[q][0])
    a.set_title(t,loc='left',fontsize=11,fontweight='bold',color=ink); a.set_xlabel('Year',color=ink); a.tick_params(colors=mut,length=3)
    for s in('top','right'): a.spines[s].set_visible(False)
    print(star,'best',l[i],'scatter',{u:round(float(np.std(r[F.g==u])),1) for u in F.U})
    pd.DataFrame(dict(bjd=F.t.round(5),speed_without_inner_planet=y.round(2),error=F.e.round(2),instrument=F.g)).to_csv(f'exo/out/fig_{star}.csv',index=False)
ax[0].set_ylabel('Speed of the star, inner planet removed (m/s)',color=ink); ax[0].legend(loc='best',frameon=False,fontsize=9,handletextpad=.2); f.savefig('exo/hosts.png')
