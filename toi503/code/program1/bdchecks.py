exec(open('bdstats.py').read().split('for args in')[0])
def adjust(Q,S,b,t,o,scale):
 # Inject residual difference from adopted K in m/s across the broad stellar profile.
 vel=-np.sin(2*np.pi*(t-T0)/P)*scale
 cb=CubicSpline(V,b)
 change=(cb(V[None,:]-vel[:,None]/1e3)-b[None,:])*1e3
 return Q-change+np.average(change[o],axis=0,weights=S[o])
def bcheck(ref,lo=0,hi=48):
 z=read(ref);t=z['t'];o=z['out'];Q,S,b=summed(z,lo,hi);g=photgeom(t);p,c,M,wt,i=fit(Q,S,b,g)
 print(ref,lo,hi,'initial',stats(p).round(3),'base',c)
 for sc in [-100,-30,0,30,100]:
  print('K offset',sc,stats(fit(adjust(Q,S,b,t,o,sc),S,b,g)[0]).round(3))
 # detrend residual profile using out-of-transit rows. Profile evolution linear in time, or variance-weighted mean.
 for m in [o&(t<T0),o&(t>T0),o]:
  q=Q-np.average(Q[m],axis=0,weights=S[m])
  print('out epoch count',m.sum(),stats(fit(q,S,b,g)[0]).round(3))
 T=np.c_[np.ones(len(t)),(t-T0)*24]
 beta=np.linalg.lstsq(T[o],Q[o],rcond=None)[0]
 print('linear OOT',stats(fit(Q-T@beta,S,b,g)[0]).round(3))
 for sec in [0,300]:
  for u in [-.15,.15]:
   gg=photgeom(t,qt,u,sec)
   print('limb',u,'sec',sec,stats(fit(Q,S,b,gg)[0]).round(3))
 for width in [18,24,32,40,50]: print('fit range',width,stats(fit(Q,S,b,g,wing=width)[0]).round(3))
 for j in range(3):
  a,ss,bb=summed(z,lo,hi,fib=slice(j,j+1))
  print('fiber',j+1,stats(fit(a,ss,bb,g)[0]).round(3))
 # pseudo transits on real OOT rows. Repeat with order-preserving circular rotations.
 f,x,y=g;v=V-c
 G=lambda h:np.exp(-.5*((v[None,:]-h[:,None])/6)**2)
 A=f[:,None]*(G(23*x)-G(-23*x)); A=A-A.mean(0)
 pro=(A*Q).sum()
 rot=np.array([(np.roll(Q,j,axis=0)*A).sum() for j in range(len(t))]);print('rotations',np.round(rot,1))
 ii=np.where(o)[0];N=len(ii)
 fake=np.array([(np.roll(Q[ii],j,axis=0)[np.arange(len(t))%N]*A).sum() for j in range(N)])
 print('oot fake',round(pro,1),np.round([fake.min(),fake.max(),fake.std(),pro/fake.std()],2))
 # peak S/N of shadow known shape, and weak stellar CCF asymmetry check on OOT data
 print('even-vs-odd symmetry centers',np.round([center(b,w) for w in [12,18,24,30,36,42,48,54]],3))
for ref in ('G','Sun'):bcheck(ref)

