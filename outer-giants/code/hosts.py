# known planet hosts with CORALIE nights where Exopost's most likely companion is of planet mass and matches no known planet
import pandas as pd,numpy as np
g=pd.read_csv('exo/census.csv',dtype={'gaia_dr4_id':str}); n=pd.read_csv('nasa_all.csv'); g=g[g.known.notna()&(g.known!='')]; n['host']=n.pl_name.str.replace(r' [b-z]$','',regex=True); g['host']=g.known.str.replace(r' [b-z]$','',regex=True)
for c in('top_p_exist','top_mass_mjup_50','top_sep_au_50'): g[c]=pd.to_numeric(g[c],errors='coerce')
L=[]
for _,r in g.iterrows():
    p=n[n.host==r.host]; a=p.pl_orbsmax.fillna((p.pl_orbper/365.25)**(2/3)).values; far=np.min(abs(np.log(r.top_sep_au_50/a))) if len(a) and np.isfinite(a).any() else np.nan
    L.append(dict(nm=r.nm,nights=r.nights,spec=r.spec,p=r.top_p_exist,m=r.top_mass_mjup_50,a=r.top_sep_au_50,far=far,known='; '.join('%s %.2fAU %.2fMJ'%(x.pl_name[-1],y,x.pl_bmassj) for x,y in zip(p.itertuples(),a)),id=r.gaia_dr4_id))
L=pd.DataFrame(L); print(len(L)); q=L[(L.p>.6)&L.m.between(.2,40)&(L.far>.35)&(L.nights>=10)].sort_values('nights',ascending=False); pd.set_option('display.width',220); print(q.round(2).to_string(index=False)); print('spectra',q.spec.sum()); q.to_csv('exo/hosts.csv',index=False)
