"""blind package: 2 real cluster stars, 1 real star without a signal, 2 made-up stars (noise only) ; order shuffled, key kept outside the package"""
import sys,numpy as np,pandas as pd,hs,glob; from astropy.io import fits
R=pd.read_pickle('speeds.pkl'); rng=np.random.default_rng(20270102); src=open('gpper.py').read().split('z0s=[')[0]; out=[]
def tab(key,t0):
    o=hs.load(key,R); d=pd.DataFrame(dict(day=(o.t-t0).round(5),data_set=pd.factorize(o.ins)[0]+1,speed_ms=(o.v-o.v.median()).round(2),error_ms=o.s.round(2),line_width_kms=o.fwhm.round(4),line_asymmetry_ms=(o.bis*1000).round(2),line_depth=o.contrast.round(3))); return d,o
def lc(epic,t0):
    L=[]
    for f in sorted(glob.glob(f'k2lc/hlsp_everest_k2_llc_{epic}-c*.fits')):
        d=fits.open(f)[1].data; q=(d['QUALITY']&(2**0|2**1|2**2|2**3|2**5|2**6|2**7|2**8|2**14|2**15))==0; ok=np.isfinite(d['TIME'])&np.isfinite(d['FLUX'])&q; L.append(pd.DataFrame(dict(day=(d['TIME'][ok]+2454833-2400000-t0).round(4),flux=(d['FLUX'][ok]/np.median(d['FLUX'][ok])).round(6))))
    return pd.concat(L)
def fake(key,seed,t0):
    g={}; sys.argv=['x',key]; exec(src,g); z={'s129.443+19.599':[.5,np.log(28),np.log(25),9.5,-.6],'s129.167+20.610':[.5,np.log(21),np.log(20),8.9,-.5]}[key]; L=g['ch'](np.array(z)); K=L@L.T-g['BB']; y=np.random.default_rng(seed).multivariate_normal(np.zeros(len(K)),K+1e-6*np.eye(len(K))); d,o=tab(key,t0); d['speed_ms']=y.round(2)
    for c in ('line_width_kms','line_asymmetry_ms','line_depth'): d[c]=d[c].values[np.random.default_rng(seed+1).permutation(len(d))] if False else d[c]
    return d
T=dict(a='s129.167+20.610',b='s129.443+19.599'); items=[('JS142',T['a'],None,'212021375'),('JS196',T['b'],None,'211958260'),('OC245',"s64.139+21.907",None,None),('fake196',T['b'],5,None),('fake142',T['a'],9,None)]; order=rng.permutation(len(items)); key=[]
for n,i in enumerate(order):
    nm,k,sd,ep=items[i]; L='ABCDE'[n]; t0=55000+float(rng.integers(0,300)); d=fake(k,sd,t0) if sd else tab(k,t0)[0]; 
    if sd: d['day']=(d['day']+rng.normal(0,.01,len(d))).round(5); d=d.drop(columns=['line_width_kms','line_asymmetry_ms','line_depth'])
    d.sort_values('day').to_csv(f'../check-b/star_{L}_speeds.csv',index=False); key.append((L,nm,t0))
    if ep:
        lc(ep,t0).to_csv(f'../check-b/star_{L}_brightness.csv',index=False); c=np.load(f"col_{'js142' if nm=='JS142' else 'js196'}.pkl.npz",allow_pickle=True); S=c['S'].copy(); m=np.char.startswith(c['mask'].astype(str),'G')
        for g in (m,~m):
            if g.sum(): S[g]-=np.nanmedian(S[g],0)
        sdv=1.4826*np.nanmedian(abs(S-np.nanmedian(S,1)[:,None]),0); q=dict(day=(c['bjd']-2400000-t0).round(5),data_set=np.where(m,1,2))
        for b,o in (('blue',range(8,31)),('green',range(31,49)),('red',range(49,S.shape[1]))):
            o=np.array([j for j in o if np.isfinite(sdv[j]) and sdv[j]>0]); w=np.where(np.isfinite(S[:,o]),1/sdv[o]**2,0); q[b+'_ms']=((np.nan_to_num(S[:,o])*w).sum(1)/w.sum(1)).round(2); q[b+'_err']=(1/np.sqrt(w.sum(1))).round(2)
        pd.DataFrame(q).to_csv(f'../check-b/star_{L}_speeds_by_colour_single_exposures.csv',index=False)
open('blindkey.txt','w').write('\n'.join(map(str,key)))
