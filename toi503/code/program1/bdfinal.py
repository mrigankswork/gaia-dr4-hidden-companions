"""Report the free orbital amplitude result specified in PLAN-BD. Repeat initializations separately in bdnuis.py."""
exec(open('bdnuis.py').read().split("if __name__")[0].replace('for a in [-25,0,25]:','for a in [25]:'))
def main(ref,lo,hi,nboot):
 z=read(ref);t=z['t'];g=photgeom(t);o=z['out'];Q,S,b=summed(z,lo,hi);n=len(t)
 def run(q=Q,s=S,bb=b,t0=t,gg=g,mm='sine'):
  a=nuis(q,s,bb,t0,gg,o,mm,pr=False)[0]
  return stats(a)
 p,r,M,i=nuis(Q,S,b,t,g,o,'sine',pr=False);p0=stats(p);print('range',ref,lo,hi,'A B lambda width height',p0.round(3))
 d={key:[] for key in ['order','oot','block3','block6','phot','orderJK','frameJK3','frameJK5','frameJK8']};orders=np.arange(lo,hi);orders=orders[np.isfinite(z['base'][orders,0])]
 for k in range(nboot):
  d['order'].append(run(*summed(z,order=rng.choice(orders,len(orders)))))
  for width in [0,3,6]:
   if width==0:
    idx=rng.choice(np.where(o)[0],n);tag='oot'
   else:
    idx=(rng.integers(0,n,size=(n//width+1,1))+np.arange(width)[None,:]).ravel()[:n]%n;tag='block'+str(width)
   noise=r[idx]*np.sqrt(S[idx][:,i]/S[:,i]);qq=Q.copy();qq[:,i]=M+noise-np.average(noise[o],axis=0,weights=S[o][:,i])
   d[tag].append(run(q=qq))
  if k<140:
   gg=photgeom(t,rng.multivariate_normal(qt,ct),rng.normal(0,.1));d['phot'].append(run(gg=gg))
 for j in orders:d['orderJK'].append(run(*summed(z,order=orders[orders!=j])))
 for width in [3,5,8]:
  for j in range(0,n,width):
   m=(np.arange(n)<j)|(np.arange(n)>=j+width)
   # recompute residual baseline without the deleted spectra
   qq=Q[m]-np.average(Q[m&o],axis=0,weights=S[m&o]);d['frameJK'+str(width)].append(run(qq,S[m],b,t[m],tuple(a[m] for a in g)))
 for key,a in d.items():
  print(key,'sigma',np.round(np.std(a,0)*(np.sqrt(len(a)-1) if 'JK' in key else 1),3),'range',np.round(np.array([np.min(a,0),np.max(a,0)])[:,:3].ravel(),3))
 if (lo,hi)==(0,48):
  for of in [-1,0,1]:
   gg=geo(t,t0=T0+(qt[0]+of)/1440,b=qt[3],k=qt[2],a=qt[4])
   print('timing offset min',of,run(gg=gg).round(3))
  for u in [-.15,.15]:
   for sec in [0,300]:print('limb delta',u,'exp',sec,run(gg=photgeom(t,qt,u,sec)).round(3))
  for j in range(3):print('fiber',j+1,run(*summed(z,lo,hi,fib=slice(j,j+1))).round(3))
  for m in [o&(t<T0),o&(t>T0),o]:
   print('baseline',m.sum(),run(Q-np.average(Q[m],axis=0,weights=S[m])).round(3))
  cal=np.load('cal503.npz')['y'];cb=CubicSpline(V,b)
  delta=(cb(V[None,:]-(cal-cal.mean())[:,None]/1000)-b)*1000
  print('etalon',run(Q+delta-np.average(delta[o],axis=0,weights=S[o])).round(3))
  for mm in ['linear','quadratic','frame','frame-shape','linear-shape']:print(mm,run(mm=mm).round(3))
  print('frame projected velocity zero shifts, km/s')
  for vel in [-2,-1,0,1,2]:print(vel, np.degrees(np.arctan2(-(p[1]-vel/np.average(g[2],weights=g[0]**2)),p[0])).round(2))
 np.savez('final'+ref+str(lo)+'_'+str(hi)+'.npz',**d,p=p,M=M,i=i,resid=r,vc=center(b),Q=Q,S=S,base=b,t=t,g=g,o=o)
if __name__=='__main__':
 for a in [('G',0,48,400),('G',0,33,250),('G',35,48,250),('Sun',0,48,120)]:main(*a)

