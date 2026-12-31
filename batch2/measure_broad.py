"""AFTER the test: velocities of the fast-spinning stars, whose wide lines measure.py cannot fit. python3 batch2/measure_broad.py <folder with spectra> <tic>
Same line list and curve as measure.py, but the dip is fitted with the shape of a spinning star over +-140 km/s. The error is the scatter of ten interleaved tenths of the lines. Writes batch2/broad_<tic>.csv. These numbers do not count for the verdicts of the frozen rules."""
import sys; tic=sys.argv[2]; D=sys.argv[1]; src=open('batch2/measure.py').read(); sys.argv=['x',D]; exec(src[src.index('import csv'):src.index('out=[]; cc=[]')]); from scipy.optimize import least_squares
def star(v,m,w,a,c,d,q): x=np.linspace(-1,1,41); k=np.sqrt(1-x*x)+.6*np.pi/4*(1-x*x); k/=k.sum(); return c+d*(v-m)/100+q*((v-m)/100)**2-a*(k[None]*np.exp(-.5*((v[:,None]-m-w*x[None])/4.5)**2)).sum(1)
def fitb(o,p0,free=True):
    g=abs(V-p0[0])<140; f=lambda p:o[g]-star(V[g],p[0],*(p[1:] if free else (p0[1],*p[1:]))); r=least_squares(f,p0 if free else [p0[0],*p0[2:]],x_scale=[1,5,.02,.02,.02,.02] if free else [1,.02,.02,.02,.02]); return r.x
out=[]; C2=[]
for r in csv.DictReader(open('batch2/exposures.csv')):
    if r['tic']!=tic: continue
    h=fits.open(f"{D}/{r['dp_id']}.fits"); H=h[0].header; w,f=[np.asarray(h[1].data[c][0],float) for c in('WAVE','FLUX')]; k=np.isfinite(f)&(w>4150)&(w<6850); C2.append((r,H,lines(w[k],flat(w[k],f[k]))))
M0=np.average([ccf(A) for _,_,A in C2],0,weights=[float(H.get('SNR',1))**2 for _,H,_ in C2]); S=[(least_squares(lambda p:(M0-star(V,*p))[abs(V-m)<140],[m,w,.05,1,0,0],x_scale=[5,5,.02,.02,.02,.02])) for m in(-40,0,20,40,80) for w in(10,30,60,100)]; b=min(S,key=lambda s:s.cost/ (abs(V-s.x[0])<140).sum() if 3<abs(s.x[1])<250 and s.x[2]>.003 and abs(s.x[0])<150 else 9).x; print(tic,'mean curve: centre %.1f km/s, spin %.0f km/s, depth %.3f'%(b[0],abs(b[1]),b[2]))
for r,H,A in C2:
    o=ccf(A); p=fitb(o,b,False); p1=[p[0],b[1],*p[1:]]; e=np.std([fitb(ccf(A,np.arange(j,len(mc),10)),p1,False)[0] for j in range(10)],ddof=1)/10**.5; bh=H.get('ESO DRS BARYCORR',H.get('ESO DRS BERV')); t=T[tic]; bv=SkyCoord(float(t['ra'])*u.deg,float(t['dec'])*u.deg).radial_velocity_correction('barycentric',obstime=Time(H['MJD-OBS']+H['EXPTIME']/2/86400,format='mjd',location=SITE)).to_value(u.km/u.s)
    n=np.std((o-star(V,*p1))[abs(V-p[0])<140]); out.append(dict(tic=tic,file=r['dp_id'],instrument=r['instrument'],date=H['DATE-OBS'][:19],snr=round(float(H.get('SNR',0)),1),velocity_km_s=round(p[0]+bv-bh,3),error_km_s=round(e,3),spin_km_s=round(abs(b[1]),1),dip_over_noise=round(p[1]/n,1),usable=int(p[1]/n>5 and e<5))); print(*out[-1].values())
w=csv.DictWriter(open(f'batch2/broad_{tic}.csv','w',newline=''),out[0],lineterminator='\n'); w.writeheader(); w.writerows(out)
