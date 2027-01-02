exec(open('extract.py').read().split('if __name__')[0])
TOI={'503':('20250210',2460716.8531385,3.6773543,4640.,27.,.0767),'39':('20250629',2460855.92308738,21.08719422,1257.*1.246,0.,.20)}
def mask(ref):
 if ref=='Sun':
  rf=glob.glob('../../t1260/l1/*20250228.56505*fits')[0]
 else:rf=glob.glob('l1/*20250613.23343*fits')[0]
 p,y,n,sk,b=read(rf);wr=wave(rf);bv=times([p])[1][0]
 return wr[1]*(1+(bv-1000*p['TARGRADV'])/C),y[1].astype(float)
def main(name,ref='Sun'):
 day,t0,P,K,gamma,dur=TOI[name]
 fs=sorted(f for f in glob.glob('l1/KP.'+day+'.*_L1.fits') if '39841.06' not in f and header(f)['TARGNAME'] in ['Kepler-39','TOI-503'])
 pp,Y,N,sk,b=zip(*(read(f) for f in fs));Y=np.array(Y);N=np.array(N);t,bv=times(pp)
 print(name,len(t),t[[0,-1]],bv[[0,-1]],flush=True); w=wave(fs[0]);wr,yr=mask(ref)
 V=np.arange(-70,71,1.);dt=t-t0;out=abs(dt)>dur*.55
 orbit=-K*np.sin(2*np.pi*dt/P);rv=gamma*1000+orbit-bv
 mapp=np.full((3,48,len(fs),len(V)),np.nan);sc=mapp.copy();stat=np.zeros((3,48,len(fs),3))
 for k in range(48):
  w0=w[1,k]*(1+np.mean(rv)/C)**-1
  use=((w0>4460)&(w0<5860))|((w0>6000)&(w0<6270))|((w0>6330)&(w0<6440))|((w0>6610)&(w0<6860))
  use&=(X>160)&(X<3920)&(np.interp(w[1,k],am['g'],am['bad'].astype(float))==0)
  if use.sum()<400:continue
  a=yr[k];a=a/np.maximum(gf(a,90),1);a=gf(a,1.)-gf(a,32.)
  if np.min(wr[k])<=0:continue
  o=int(np.sign(wr[k,1]-wr[k,0]));A=CubicSpline(wr[k,::o],a[::o])(w0[None,:]/(1+V[:,None]*1e3/C));A=A[:,use]
  for j in range(3):
   v0=w[j,k];o=int(np.sign(v0[1]-v0[0]));fl=Y[:,j,k].astype(float)
   if not o or not np.all(np.diff(v0)*o>0):continue
   y=np.array([CubicSpline(v0[::o],f[::o])(w0*(1+r/C)) for f,r in zip(fl,rv)])
   cont=gf(y,65,axis=1);val=np.median(cont[:,use],axis=1)
   if np.median(val)<20:continue
   cont=np.maximum(cont,np.maximum(val[:,None]*.18,1))
   y=y/cont;sigma=np.sqrt(cont+N[:,k,None]**2)/cont
   med=np.median(y[out],axis=0);bad=abs(y-med)>5*sigma
   y[bad]=np.broadcast_to(med,y.shape)[bad]
   y=y-gf(y,32,axis=1)
   y=y[:,use];sig=sigma[:,use];mask_=~bad[:,use]
   wt=mask_/sig**2
   mean=(y[out]*wt[out]).sum(0)/np.maximum(wt[out].sum(0),1)
   # Residual high-frequency flux anticorrelated with the locally occulted photospheric absorption pattern
   mapp[j,k]=-((y-mean)*wt)@A.T
   sc[j,k]=wt@(A*A).T
   stat[j,k,:,0]=val;stat[j,k,:,1]=np.std(y-mean,axis=1);stat[j,k,:,2]=np.median(sig,axis=1)
   if j==0:
    if 'base' not in locals():base=np.full((48,len(V)),np.nan)
    base[k]=mean@A.T/np.sum(A*A,axis=1)
 print('done',flush=True);np.savez('shadow'+name+ref+'.npz',t=t,V=V,mapp=mapp,sc=sc,stat=stat,base=base,out=out,orbit=orbit,bv=bv,f=fs)
if __name__=='__main__':main(*sys.argv[1:])
