"""as jfit.py, but CORALIE zero points tied to what five other stars show: C98-C07 = -51 +- 10, C14-C07 = +2.5 +- 10, C24-C07 = +8 +- 12 m/s (stars: HD 823, 24045, 361, 149079, 109252; the star itself left out where possible)"""
import sys; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); from jfit import *
SH={'C98':-51.,'C07':0.,'C14':2.5,'C24':8.}; SD={'C98':10.,'C07':7.,'C14':10.,'C24':12.}
if __name__=='__main__':
    star,src,hip,M1,eM1,nc,seed,tag=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]),sys.argv[8]; op=sys.argv[9:]; kw={k:float(v) for k,v in(x.split('=') for x in op if '=' in x)}; op=[x for x in op if '=' not in x]
    f=float(kw.pop('wid',1)); F=make(star,src,hip,M1,eM1,nc,op,kw.pop('vr',0.),Pin=kw.pop('Pin',None),Pmin=kw.pop('Pmin',300.)); v=F.n.v.values.astype(float); C=np.array([g in SH for g in F.g]); v=v-np.array([SH.get(g,0.) for g in F.g]); m=np.median(v[C]); F.v=np.where(C,v-m,F.v)
    G=(F.g[:,None]==F.U[None]).astype(float); F.Bv=np.c_[G,C.astype(float)]; F.Sv=np.r_[[SD[u]*f if u in SH else 1000. for u in F.U],1000.]
    kw={k:int(v) for k,v in kw.items()}; a=dict(nw=80,nopt=1500,nb=1500,ns=2500); a.update(kw); c,l,ac=run(F,seed,**a); np.savez(f'exo/out/j_{star}_{tag}_{seed}.npz',c=c[::3],l=l[::3]); report(F,c,l,f'{star} {tag} seed {seed}')
    X=c[[l.argmax()]]; rv=F.resid(X)[0]; s2=F.e**2+np.exp(X[0,7*F.nc+1:7*F.nc+1+F.nj])[F.iu]**2; w=1/s2; H=F.Bv.T@(F.Bv*w[:,None])+np.diag(1/F.Sv**2); print('   zero point shifts from the expected:',dict(zip(list(F.U)+['all'],np.linalg.solve(H,F.Bv.T@(w*rv[0])).round(1))))
