"""Five planets, six signals: velocities folded on the orbit. python3 weighed/figure.py writes figures/weighed.png and weighed/folded.csv"""
import sys; sys.path[:0]=['code','survey','weighed']; from masses import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
INK,GR,B='#191919','#666666','#257de0'; plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.edgecolor':'#c8c8c8','xtick.color':GR,'ytick.color':GR,'axes.labelcolor':GR})
RS={r['signal']:r for r in rd('weighed/results.csv')}; S={r['signal']:r for r in rd('weighed/stars.csv')}; V=rd('weighed/velocities.csv'); F,ax=plt.subplots(2,3,figsize=(9.6,5.4)); out=[]
def panel(a,nm,title,P,T,K,t,v,s,e=0,w=0):
    x=np.linspace(-.5,.5,300); a.axhline(0,color='#e2e2e2',lw=1,zorder=0); a.plot(x,K*basis(x[None,:],np.array([[e]]),np.array([[w]]))[0],color=INK,lw=1.3,zorder=2); ph=((t-T)/P+.5)%1-.5; a.errorbar(ph,v,s,fmt='o',ms=4,color=B,mec='white',mew=.5,elinewidth=.7,zorder=3); a.set_xlim(-.5,.5); a.set_title(title,loc='left',fontsize=8.8,color=INK,weight='bold'); [out.append(dict(signal=nm,phase='%.4f'%p,velocity_m_s='%.2f'%y,error_m_s='%.2f'%z)) for p,y,z in sorted(zip(ph,v,s))]; [out.append(dict(signal=nm,phase='%.4f'%p,orbit_m_s='%.2f'%y)) for p,y in zip(x[::6],(K*basis(x[None,:],np.array([[e]]),np.array([[w]]))[0])[::6])]
order=['TOI1943.01','TOI2673.01','TOI2673 second','TOI2357.01','TOI2526.01','TOI3185.01']
for a,nm in zip(ax.ravel(),order):
    k=nm if nm in S else 'TOI2673.01'; q=S[k]; D=prep([r for r in V if r['tic']==q['tic'] and r['usable']=='1']); t,v,s,ins,g=D; P,T0=float(q['period_d']),float(q['mid_time_bjd']); lab='TOI-'+k[3:7]
    if k=='TOI2673.01':
        x,C,j=two([r for r in V if r['tic']==q['tic'] and r['usable']=='1'],q); s=np.hypot(s,j); c1=-x[0]*np.sin(2*np.pi*(t-T0)/P); c2=-x[2]*np.sin(2*np.pi*(t-x[4])/x[3])
        if nm==k: panel(a,nm,f'{lab}: {P:.2f} days, 14.5 Earths',P,T0,1000*x[0],t,1000*(v-x[1]-c2),1000*s)
        else: panel(a,nm,f'{lab}: second signal, {x[3]:.2f} days',x[3],x[4],1000*x[2],t,1000*(v-x[1]-c1),1000*s)
        continue
    sc,i,K,eK,qq,l1,jit=score(D,P,T0,False); e,w=Eg[i,0],Wg[i,0]; j=dict(zip(np.unique(ins),np.atleast_1d(jit[i]))); s=np.hypot(s,[j[x] for x in ins]); m=K[i]*basis(((t-T0)/P)[None,:],np.array([[e]]),np.array([[w]]))[0]; r=v-m
    for x in np.unique(g): h=g==x; r[h]-=np.average(r[h],weights=1/s[h]**2)
    panel(a,nm,f"{lab}: {P:.2f} days, {float(RS[k]['mass_earth']):.0f} Earths",P,T0,1000*K[i],t,1000*(r+m),1000*s,e,w)
[a.set_ylabel('velocity, m/s') for a in ax[:,0]]; [a.set_xlabel('fraction of an orbit after mid-dip') for a in ax[1]]; [a.spines[k].set_visible(False) for a in ax.ravel() for k in('top','right')]; F.tight_layout(w_pad=1.6,h_pad=1.8); F.savefig('figures/weighed.png',dpi=190); ks=['signal','phase','velocity_m_s','error_m_s','orbit_m_s']; w=csv.DictWriter(open('weighed/folded.csv','w',newline=''),ks,lineterminator='\n',restval=''); w.writeheader(); w.writerows(out)
