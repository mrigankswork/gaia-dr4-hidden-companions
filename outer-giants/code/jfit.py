"""joint one- or two-companion fit for the exo/ stars. usage: jfit.py star source_id hip M1 eM1 nc seed tag [options of joint2.F2] ; velocities from exo/out/<star>.csv (+ _HARPS,_NIRPS files)"""
import sys,os; sys.path.insert(0,'.'); from joint2 import *
W=np.array([-.0082,-.0541,.0161])
def shift(ra,de): a,d=np.radians(ra),np.radians(de); return np.array([-np.cos(a)*np.sin(d)*W[0]-np.sin(a)*np.sin(d)*W[1]+np.cos(d)*W[2],np.sin(a)*W[0]-np.cos(a)*W[1]])
HG=pd.read_csv('outer/hgca.csv',header=None,names=['hip','gid','pr','pd','er','ed','chi2']).drop_duplicates('hip').set_index('hip'); HP=pd.concat([pd.read_csv(f) for f in('exo/hipy.csv','exo/hip5.csv','exo/hiph.csv')]).drop_duplicates('hip').set_index('hip')
def make(star,src,hip,M1,eM1,nc,opt,VR,P0='wide',Pin=None,Pmin=300.):
    L=[pd.read_csv(f'exo/out/{star}.csv').rename(columns={'s':'e','ins':'g'})]
    for x in('HARPS','NIRPS'):
        f=f'exo/out/{star}_{x}.csv'
        if os.path.exists(f): L.append(pd.read_csv(f).rename(columns={'s':'e'}).assign(g={'HARPS':'H8','NIRPS':'N'}[x]))
    d=pd.concat(L)[['t','v','e','g']]; 
    if 'onlyC' in opt: d=d[d.g.str.startswith('C')]
    if 'noC98' in opt: d=d[d.g!='C98']
    d['t']+=2400000.; d.to_csv(f'rv/clean_X{star}_{os.getpid()}.csv',index=False)
    g=HG.loc[hip]; p=HP.loc[hip]; sh=shift(p.ra,p.dec); hg=None if 'rawhip' in opt else (g.pr+sh[0],g.pd+sh[1],g.er,g.ed)
    return F2(src=src,M1=M1,eM1=eM1,nc=nc,opt=opt,star=f'X{star}_{os.getpid()}',hip=(p.ra,p.dec,p.pm_ra,p.pm_de,p.e_ra_rad,p.e_de_rad,p.e_pm_ra,p.e_pm_de),Pmin=Pmin,vr=VR,hg=hg,P0=P0,Pin=Pin)
if __name__=='__main__':
    star,src,hip,M1,eM1,nc,seed,tag=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]),sys.argv[8]; op=sys.argv[9:]; kw={k:float(v) for k,v in(x.split('=') for x in op if '=' in x)}; op=[x for x in op if '=' not in x]; t0=time.time()
    F=make(star,src,hip,M1,eM1,nc,op,kw.pop('vr',0.),Pin=kw.pop('Pin',None),Pmin=kw.pop('Pmin',300.)); os.replace(f'rv/clean_X{star}_{os.getpid()}.csv',f'exo/out/used_{star}_{tag}_{seed}.csv'); print('visits',len(F.y),'nights',len(F.t),'parallax %.3f'%F.plx,'Hipparcos residual sigma',(F.yh/F.eh).round(2) if F.hip else None); kw={k:int(v) for k,v in kw.items()}
    if nc==0: gr=np.linspace(np.log(.003),np.log(2),60)
    a=dict(nw=80,nopt=1500,nb=1500,ns=2500); a.update(kw); c,l,ac=run(F,seed,**a); np.savez(f'exo/out/j_{star}_{tag}_{seed}.npz',c=c[::3],l=l[::3]); report(F,c,l,f'{star} {tag} seed {seed}'); print('   sec %.0f'%(time.time()-t0))
