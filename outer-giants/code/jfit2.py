"""clean joint fit for hosts (after Astra's check): input = exo/out/<star>.csv from plain.py, before subtraction of any planet, with the zero points removed ONCE by hostrv.load; era offsets then have mean 0 and widths (10,7,10,12)*wid m/s for CORALIE, SDH/sqrt2 each for HARPS before/after June 2015. All planets are fitted together, on the sky too."""
import sys,shutil; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); from jfit import *
SD={'C98':10.,'C07':7.,'C14':10.,'C24':12.}; SDH=float(os.environ.get('SDH','3'))/2**.5
star,src,hip,M1,eM1,nc,seed,tag=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]),sys.argv[8]; op=sys.argv[9:]; kw={k:float(v) for k,v in(x.split('=') for x in op if '=' in x)}; op=[x for x in op if '=' not in x]; wid=kw.pop('wid',1)
F=make(star,src,hip,M1,eM1,nc,op,kw.pop('vr',0.),Pin=kw.pop('Pin',None),Pmin=kw.pop('Pmin',300.)); v=F.n.v.values.astype(float); C=np.array([g[0]=='C' for g in F.g]); w=v.copy()
for m in(C,~C):
    if m.any(): w[m]-=np.median(v[m])
F.v=w; G=(F.g[:,None]==F.U[None]).astype(float); cols=[m.astype(float) for m in(C,~C) if m.any()]; F.Bv=np.c_[G,np.array(cols).T]; F.Sv=np.r_[[SD[u]*wid if u[0]=='C' else SDH for u in F.U],[1000.]*len(cols)]
kw={k:int(v) for k,v in kw.items()}; a=dict(nw=80,nopt=1500,nb=1500,ns=2500); a.update(kw); c,l,ac=run(F,seed,**a); np.savez(f'exo/out/j2_{star}_{tag}_{seed}.npz',c=c[::3],l=l[::3]); report(F,c,l,f'{star} {tag} seed {seed}')
X=c[[l.argmax()]]; rv=F.resid(X)[0]; s2=F.e**2+np.exp(X[0,7*F.nc+1:7*F.nc+1+F.nj])[F.iu]**2; w=1/s2; Hh=F.Bv.T@(F.Bv*w[:,None])+np.diag(1/F.Sv**2); print('   zero points',dict(zip(list(F.U)+['C','H'][:len(cols)] if C.any() else list(F.U)+['H'],np.linalg.solve(Hh,F.Bv.T@(w*rv[0])).round(1))))
