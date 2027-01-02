"""usage show.py TARGET SCALE: speeds per file and night, by colour"""
import sys,numpy as np; T,SC=sys.argv[1:3]; z=np.load(f'map_{T}_{SC}.npz'); V,E=z['V'],z['E']; B=dict(blue=range(12,24),green=range(24,35),red1=range(36,48),red2=range(54,67),GREEN=range(12,35),RED=range(35,67),ALL=range(12,67))
def wm(v,e,fl=10.):
    m=np.isfinite(v)&np.isfinite(e)&(e<400)
    if m.sum()<4: return np.nan,np.nan
    v,e=v[m],np.hypot(e[m],fl); u=np.median(v)
    for _ in range(10): q=abs(v-u)<3.5*np.hypot(e,15); u=np.average(v[q],weights=1/e[q]**2)
    w=1/e[q]**2; return u,np.sqrt(1/w.sum())*max(1,np.sqrt(np.mean((v[q]-u)**2/e[q]**2)))
M=np.array([[wm(V[i][:,list(k)].ravel(),E[i][:,list(k)].ravel()) for k in B.values()] for i in range(len(V))]); r=z['n']==z['ref']; 
for j in range(len(B)): w=1/M[r,j,1]**2; M[:,j,0]-=np.nansum(w*M[r,j,0])/w.sum()
print(T,SC,'| BJD-2460000 snr |',' | '.join('%11s'%k for k in B))
for i in range(len(V)): print('%12.3f %4.0f bary %6.2f | '%(z['bjd'][i]-2460000,z['snr'][i],z['bv'][i]/1e3)+' | '.join('%6.1f+-%4.1f'%tuple(x) for x in M[i]))
for n in sorted(set(z['n'])): i=z['n']==n; w=1/M[i,:,1]**2; print('night %d (%d files)            | '%(n-2460000,i.sum())+' | '.join('%6.1f+-%4.1f'%(a,b) for a,b in zip(np.nansum(w*M[i,:,0],0)/np.nansum(w,0),np.nansum(w,0)**-.5)))
