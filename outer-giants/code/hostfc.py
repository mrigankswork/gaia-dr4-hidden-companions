# forecasts of the outer orbits from the corrected joint chains
import sys; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); from jfit import *
yr=lambda t:2000+(t-2451545)/365.25; jd=lambda y:2451545+(y-2000)*365.25
for star,src,hip,M,tags,vr,Pin in [('HD216770p','6610107504955838336',113238,.90,['twoF_1','twoF_2'],0,116.05),('HD128356p','6223838830917236224',71481,.77,['two_1','two_2'],0,290.7),('HD44219p','3001428566419966592',30114,1.08,['two_1','two_2'],-12.19,472.8)]:
    F=make(star,src,hip,M,.05,2,[],vr,Pin=Pin,Pmin=1500.); os.remove(f'rv/clean_X{star}_{os.getpid()}.csv'); c=np.concatenate([np.load(f'exo/out/j2_{star}_{t}.npz')['c'] for t in tags]); c=c[np.random.default_rng(1).permutation(len(c))[:3000]]
    T=jd(np.arange(2014,2040,.05)); q=F.rv(F.el(c,1),T); q=q if q.shape[0]==len(c) else q.T; g=lambda a:np.percentile(a,[50,2.5,97.5]).round(2); i=lambda y:int(round((y-2014)/.05))
    print(star,'speed change 2027.5->2029.5',g(q[:,i(2029.5)]-q[:,i(2027.5)]),'2027.5->2031.5',g(q[:,i(2031.5)]-q[:,i(2027.5)])); w=(yr(T)>2020); print('   next maximum after 2020 (yr)',g(yr(T[w])[q[:,w].argmax(1)]),' next minimum after 2020',g(yr(T[w])[q[:,w].argmin(1)]),'| planet share of samples <13:',None)
