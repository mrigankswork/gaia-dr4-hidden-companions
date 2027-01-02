import sys; exec(open('exo/tess/spot.py').read().split('L=[]')[0])
tload=load
# a. brightness change of the planted spot of the red team (local depth 0.111 x contrast, sigma 3.3 km/s, whole line FWHM 10.0 km/s)
c=lambda l,T,T0=5584:1-np.expm1(14387.8/l/T0)/np.expm1(14387.8/l/T)
for T,a in((4584,.152),(3584,.111)):
    share=a*3.3/(10.0/2.3548); ph=np.linspace(0,TAU,2000); mu=np.maximum(0,np.cos(ph)); dip=share*c(.786,T)*mu*(.4+.6*mu); print('planted spot %d K: covers %.1f %% of the light, TESS half swing at its period %.2f %% (fundamental), full dip %.1f %%'%(T,100*share,100*abs(2*np.mean(dip*np.cos(ph))),100*dip.max()))
# b. star's own spin in the speeds: CORALIE leftovers at 9.10 d, by season
sys.argv=['x']; exec(open('exo/lead.py').read().split("if __name__=='__main__'")[0]); o=cs.prep(cs.R[cs.R.nm=='HD103559']); o=o[abs(o.v-o.v.median())<400].reset_index(drop=True); s=S(o)
q,X=s.fit([P0],n=8,wd=.0004); b,_,r=s.lin(X); s.jit(r); q,X=s.fit([P0],n=8,wd=.0004); b,_,r=s.lin(X); print('nights',len(o),'K %.1f, leftover scatter %.1f m/s'%(abs(b[0]),r.std())); yr=np.floor((o.t-51544-120)/365.25); A=[]
for y in np.unique(yr):
    m=(yr==y).values
    if m.sum()>=12: t=o.t[m].values; D=np.c_[np.ones(m.sum()),np.cos(TAU*t/9.1),np.sin(TAU*t/9.1)]; bb=np.linalg.lstsq(D,r[m],rcond=None)[0]; A.append((2000+y,m.sum(),np.hypot(*bb[1:])))
print('own spin in speed, half swing by season',[(int(a),n,round(k,1)) for a,n,k in A])
# c. transit search around the time given by the speed orbit
f=q.x; tt=np.arange(57000,57000+P0,.001); cur=b[0]*kep(tt,np.exp(f[0]),*f[1:4]); P=np.exp(f[0]); e=f[1]**2+f[2]**2; w=np.arctan2(f[2],f[1])+(np.pi if b[0]<0 else 0); nu=np.pi/2-w; E=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(nu/2)); T0=57000+P*(f[3]+(E-e*np.sin(E))/TAU); ci=np.array([np.cos(TAU*o.t/P0),np.sin(TAU*o.t/P0),*[(o.ins==g)*1. for g in s.G]]).T; cc=np.linalg.lstsq(ci/s.sg[:,None],s.v/s.sg,rcond=None)[0]; ph=np.arctan2(cc[1],cc[0]); Tc=(ph+np.pi/2)/TAU*P0
print('P %.5f e %.3f; transit phase (days after 57000 mod P): eccentric %.3f, circle %.3f'%(P,e,(T0-57000)%P0,(Tc-57000)%P0))
T,Y=[],[]
for g in sorted(glob.glob('exo/tess/lc/*qlp*297060174*')):
    s0,L=tload(g); k='KSPSAP_FLUX' if 'KSPSAP_FLUX' in L else 'DET_FLUX'; t,y=L[k]; z=1.4826*np.median(abs(y-np.median(y))); m=abs(y-np.median(y))<6*z if False else y-np.median(y)<4*z; T.append(t[m]); Y.append(1e6*(y[m]-np.median(y[m])))
N=[len(t) for t in T]; out=[]
for dP in(-.00012,-.00006,0,.00006,.00012):
    for dur in(2.,3.):
        for p in np.arange(0,P0,.02):
            nu_=de_=0
            for t,y in zip(T,Y):
                x=(t-57000-p+P0/2-(t*0))%(P0)-P0/2 if dP==0 else (t-57000-p+(P0+dP)/2)%(P0+dP)-(P0+dP)/2; m=abs(x)<dur/48; v=(1.4826*np.median(abs(y-np.median(y))))**2*max(1,1/(24*np.median(np.diff(t)))*1.) ; 
                if m.any(): nu_+=y[m].sum()/v; de_+=m.sum()/v
            out.append((dP,dur,p,nu_/de_,de_**-.5))
Q=pd.DataFrame(out,columns=['dP','dur','p','depth','err']); tc=(Tc-57000)%P0; near=abs((Q.p-tc+P0/2)%P0-P0/2)<.15*P0; print('deepest box near the speed-orbit transit time:'); print(Q[near].sort_values('depth').head(3).round(5).to_string(index=False)); print('deepest anywhere'); print(Q.sort_values('depth').head(3).round(5).to_string(index=False)); print('scatter of boxes %.0f ppm; a planet of 1 Jupiter radius would give %.0f ppm, 3 Earth radii %.0f ppm'%(Q.depth.std(),1e6*(.10045/.907)**2,1e6*(3*.00917/.907)**2))
