"""after the test: how solid is it?  exploratory, done with the answer known"""
import sys,numpy as np,pandas as pd; sys.path.insert(0,'nirps'); import crv_comb as c, crv_test as T
G='../../publish/gaia-dr4-hidden-companions/gj784/'
R=c.combine(c.read('h')); N=T.nights(R); t,v,e,_=N.T
print('other settings:'); 
for g in ('a','h','w3','r1','r10','b1'):
    n=T.nights(c.combine(c.read(g,skip=[(4,1),(4,2),(5,1),(6,3)]))); print('  %-4s %.2f +- %.2f (scatter %.1f)'%(g,*T.swing(*n.T[:3])),end='')
n=T.nights(c.combine(c.read('a'))); print('\n   a, all 11 pieces %.2f +- %.2f'%T.swing(*n.T[:3])[:2])
L=[T.swing(np.delete(t,i),np.delete(v,i),np.delete(e,i)) for i in range(len(t))]; k=[x[0] for x in L]; print('leave one night out: %.2f to %.2f'%(min(k),max(k)),'most telling nights',[(int(t[i]-2400000),round(k[i],2)) for i in np.argsort(-abs(np.array(k)-3.40))[:5]])
Z=c.read('h')
for q in Z: 
    n=T.nights(c.combine({a:b for a,b in Z.items() if a!=q})); print('  without piece',q,'%.2f +- %.2f'%T.swing(*n.T[:3])[:2],end=';')
print(); W=1/R['s']**2
for q,V in zip(R['keys'],R['V']):
    n=T.nights(dict(v=V,e=np.full(len(V),R['s'][R['keys'].index(q)]),bjd=R['bjd'])); print('  only piece',q,'%.1f +- %.1f'%T.swing(*n.T[:3])[:2],end=';')
# free phase
A=np.c_[np.ones(len(t)),np.sin(2*np.pi*(t-2459500)/T.P0),np.cos(2*np.pi*(t-2459500)/T.P0)]; b,V,s,_L=T.gls(A,v,e); K=np.hypot(b[1],b[2]); print('\nfree timing: K %.2f +- %.2f, phase off by %.0f deg +- %.0f'%(K,V[1,1]**.5,np.degrees((np.arctan2(b[1],b[2])-np.arctan2(-2.867,4.027)+np.pi)%(2*np.pi)-np.pi),np.degrees(V[1,1]**.5/K)))
# star's own rhythm
for P in (21.15,10.57,7.05,20.0,6.67): 
    A=np.c_[np.ones(len(t)),T.curve(t),np.sin(2*np.pi*t/P),np.cos(2*np.pi*t/P)]
    if abs(P-6.67)>.1: b,V,s,_L=T.gls(A,v,e); print('  with a free %.2f-d wave as well: swing %.2f +- %.2f; that wave %.2f +- %.2f'%(P,b[1]*T.K0,V[1,1]**.5*T.K0,np.hypot(b[2],b[3]),V[2,2]**.5))
# against the published figure
p=pd.read_csv(G+'crires_points.csv',comment='#'); print(p.columns.tolist()); tp=p.iloc[:,0].values.astype(float); tp=tp if tp[0]>2e6 else tp+2458000 if tp[0]<5e3 else tp+2400000.5; vp,ep=p.iloc[:,1].values.astype(float),p.iloc[:,2].values.astype(float)
m=[(i,np.argmin(abs(t-x))) for i,x in enumerate(tp) if abs(t-x).min()<.6]; I=np.array([a for a,_ in m]); J=np.array([b for _,b in m]); d=vp[I]-v[J]; print(len(I),'shared nights; correlation %.2f; difference rms %.1f, expected %.1f'%(np.corrcoef(vp[I],v[J])[0,1],d.std(),np.sqrt(np.mean(ep[I]**2+e[J]**2)))); print('  same nights: figure %.2f +- %.2f, ours %.2f +- %.2f'%(*T.swing(tp[I],vp[I],ep[I])[:2],*T.swing(t[J],v[J],e[J])[:2]))
for i,j in zip(I,J): print('   %.1f fig %6.1f+-%.1f ours %6.1f+-%.1f curve %5.1f'%(t[j]-2400000,vp[i]-np.median(vp[I]),ep[i],v[j],e[j],T.curve(t[j])),end='\n')
un=[i for i in range(len(tp)) if i not in I]; print('only in figure:',[(round(tp[i]-2400000,1),round(vp[i],1),round(ep[i],1),round(T.curve(tp[i]),1)) for i in un]); o=np.median(d)
print('ours + figure-only nights: %.2f +- %.2f'%T.swing(np.r_[t,tp[un]],np.r_[v,vp[un]-o],np.r_[e,ep[un]])[:2])
