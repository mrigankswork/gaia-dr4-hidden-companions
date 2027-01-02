"""Linearized photon + read-noise covariance, including pixels shared between adjacent velocity bins and the uncertainty of the out-of-transit mean. Treat adjacent resampled spectral pixels as independent, ignore low-frequency continuum errors. Compare with empirical errors. No reliance on pixel independence for final uncertainties."""
exec(open('bdnuis.py').read().rsplit("if __name__",1)[0])
z=read('G');t=z['t'];o=z['out'];g=photgeom(t);D={};phcov={}
for lo,hi in [(0,48),(0,33),(35,48)]:
 Q,S,b=summed(z,lo,hi);p,r,M,i=nuis(Q,S,b,t,g,o,'sine',pr=False)
 c=center(b);v=V[i]-c;f,x,y=g
 wt=np.sqrt(S[:,i]/np.median(S));a,bb,w,h,d,e=p
 Z=np.exp(-.5*((v-(a*x+bb*y)[:,None])/w)**2)
 diff=v-(a*x+bb*y)[:,None]
 dg=CubicSpline(V,b)(V[i],1)
 # unpenalized global offset & orbital velocity
 J=np.stack([f[:,None]*col for col in [h*Z*diff*x[:,None]/w**2,h*Z*diff*y[:,None]/w**2,h*Z*diff**2/w**3,Z,np.broadcast_to(-b[i]/b.max(),Z.shape),np.ones_like(Z)]]+[np.outer(u,dg) for u in [-np.sin((t-T0)*2*np.pi/P),np.ones(len(t))]],axis=0)
 H=np.linalg.pinv((J*wt).reshape((len(J),-1)).T).reshape(J.shape)*wt
 # supplementary photometric priors handled in the empirical bootstrap
 jac=np.zeros((4,len(t),len(V)))
 jac[:,:,i]=np.concatenate([H[0:2],((bb*H[0]-a*H[1])*180/np.pi/(a*a+bb*bb))[None],H[3:4]],0)*1000/S[:,i]
 D[(lo,hi)]=jac;phcov[(lo,hi)]=np.zeros((4,4))
def step(k,A,wt,out,sig):
 for key,J in D.items():
  if not key[0]<=k<key[1]:continue
  H=(J@A)*wt
  H[:,out]-=H.sum(1,keepdims=True)*wt[out]/np.maximum(wt[out].sum(0),1)
  U=(H*sig).reshape((4,-1))
  phcov[key]+=U@U.T
# Execute same local reduction function as shadow.py and evaluate the pixel influence during reduction
src=open('shadow.py').read().rsplit("if __name__",1)[0].split(" print('done'")[0].replace("   mapp[j,k]=", "   step(k,A,wt,out,sig)\n   mapp[j,k]=")
exec(src)
main('503','G')
for key,cov in phcov.items():print('band',key,'photon error A,B,angle,height',np.sqrt(np.diag(cov)).round(4))

