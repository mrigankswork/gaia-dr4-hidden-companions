exec(open('bdnuis.py').read().split("if __name__")[0])
from astropy.io import fits
import glob
for rf in [glob.glob('l1/*20250613.23343*fits')[0],glob.glob('../../t1260/l1/*20250228.56505*fits')[0]]:
 h=fits.getheader(rf);print('mask',h.get('TARGNAME'),h.get('TARGRADV'))
allc=[]
for ref in ['G','Sun']:
 z=read(ref);t=z['t'];g=photgeom(t);o=z['out']
 for lo,hi in [(0,48),(0,16),(16,33),(35,48)]:
  Q,S,b=summed(z,lo,hi);c=center(b)
  p,r,M,i=nuis(Q,S,b,t,g,o,pr=False);x=np.array([center(b,v) for v in [15,20,25,30,34,40,45,50]])
  print(ref,lo,hi,'norders',np.isfinite(z['base'][lo:hi,0]).sum(),'centers',x.round(3),'best',stats(p).round(3))
  if ref=='G':allc.append(c)
  if lo==0 and hi==48:
   j=np.where(np.isfinite(z['base'][:,0]))[0]
   ctr=[center(summed(z,order=rng.choice(j,len(j)))[2]) for k in range(500)]
   print('bootstrap center',np.std(ctr),np.percentile(ctr,[2.5,16,50,84,97.5]))
   if ref=='G':p0=p;g0=g
zero=max(1.,np.max(abs(np.array(allc)-allc[0])))
slope=np.rad2deg(1/(p0[0]*np.average(g0[2],weights=g0[0]**2)))
print('zero, slope',zero,slope)
# Primary-fit statistical envelope plus sensitivity to the choice of baseline, shape and template
terms=[1.089,.213,.77+.177,.77-.556,.961-.77,zero*slope]
print('terms',terms,'quadrature',np.linalg.norm(terms),'Sun JK envelope',np.linalg.norm([2.245,*terms[1:]]))
print('midtime',T0+qt[0]/1440,2458492.05297+605*3.6773554)
