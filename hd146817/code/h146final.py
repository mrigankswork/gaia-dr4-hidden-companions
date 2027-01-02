"""HD 146817: speeds + Gaia DR4 single-visit positions (+ Hipparcos). usage: h146sky.py tag seed"""
import sys,numpy as np,pandas as pd,csv; sys.path.insert(0,'.'); tag,seed=sys.argv[1],int(sys.argv[2]); sys.argv=['x']; from joint2 import *
J=pd.read_csv('exo/leads/h146_joint_1.csv'); J=J[J.ins.str[0]=='C'][['t','v','s','ins']]; N=pd.read_csv('exo/leads/HD146817_HARPS_eso.csv'); J=pd.concat([J,pd.DataFrame(dict(t=N.t,v=N.v-N.v.median(),s=N.e,ins='H15'))]); pd.DataFrame(dict(t=J.t+2400000.,v=J.v,e=J.s,g=J.ins)).to_csv('rv/clean_HD146817.csv',index=False)
h=next(csv.DictReader(open('redteam/hd146817/astra/hip.csv'))); print(h) if seed==1 else None
hip=None if tag=='nohip' else tuple(float(h[k]) for k in('ra','dec','pm_ra','pm_de','e_ra_rad','e_de_rad','e_pm_ra','e_pm_de'))
kw=dict(src='5993794885009577600',M1=1.07,eM1=.05,nc=1,star='HD146817',vr=31.1,Pin=2657.)
F=F2(opt=('nohip',) if tag=='nohip' else (),**(dict(hip=hip) if hip else {}),**kw); F.lb=F.lb[:1]; F.ub=F.ub[:1]; print('Gaia visits',len(F.y),'parallax %.3f'%F.plx,'scatter about straight motion %.3f mas, typical error %.3f'%(F.y.std(),np.median(F.ea)),flush=True)
c,l,a=run(F,seed,nw=60,nopt=900,nb=500,ns=900); np.savez(f'exo/leads/h146final_{tag}_{seed}.npz',c=c,l=l); report(F,c,l,f'{tag} {seed}')
m=F.el(c,0)[4]/MJ; print('mass percentiles 2.5/16/50/84/97.5',np.percentile(m,[2.5,16,50,84,97.5]).round(2),'share below 13 MJ %.4f'%(m<13).mean(),'accept %.2f'%a)
# position likelihood alone: planet against nothing, at the same jitter grid
g=np.linspace(np.log(.003),np.log(1),80); X0=np.repeat(c[[l.argmax()]],80,0); X0[:,-1]=g; Xn=X0.copy(); Xn[:,4]=np.log(1e-6); print('positions: best ln L with orbit %.2f, without %.2f'%(F.ll(X0,True)[1].max(),F.ll(Xn,True)[1].max()))

E=F.el(c,0); t=np.arange(61380.,61720.,2)+2400000.5; R=F.rv(E,t); i=lambda m:int(round((m-61380)/2)); dr=R[:,i(61437)]-R[:,i(61618)]; sl=np.gradient(R,axis=1).argmin(1)*2+61380; mx=R.argmax(1)*2+61380; T=E[3]+J0-2400000.5; P=E[0]; tp=T+P*np.round((61440-T)/P)
for n,v in(('fall 1 Feb to 1 Aug 2027 m/s',dr),('whole swing from top to bottom m/s',2*E[8]),('closest approach MJD',tp),('steepest fall MJD',sl),('a AU',E[10]),('e',E[1]),('P',P),('K',E[8]),('m sin i',E[4]/MJ*E[7]),('mass',E[4]/MJ),('tilt',np.degrees(np.arccos(E[6]))),('closest distance AU',E[10]*(1-E[1])),('farthest AU',E[10]*(1+E[1]))): print('  %-36s %.3f (68%% %.3f to %.3f; 95%% %.3f to %.3f)'%(n,*np.percentile(v,[50,16,84,2.5,97.5])))
