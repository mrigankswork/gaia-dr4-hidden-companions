import numpy as np,hs,sys; from astropy.time import Time; rng=np.random.default_rng(1); q=lambda x:'%.3g (%.3g to %.3g), 95%%: %.3g to %.3g'%tuple(np.percentile(x,[50,16,84,2.5,97.5]))
for nm,fs,N,Ms,es,L in (('JS 142',['k142_1','k142_2','k142_5'],1,.93,.05,.55),('JS 196',['k196_1','k196_2','k196_5','k196_7','k196_8'],2,.86,.05,.36)):
    C=np.concatenate([(lambda a:a[rng.choice(len(a),3000)])(np.load(f+'.npy')) for f in fs]); C=C[C[:,-1]>C[:,-1].max()-14]; print(nm,'draws',len(C)); M=rng.normal(Ms,es,len(C))
    for j in range(N):
        a=C[:,5*j:5*j+5]; P=np.exp(a[:,0]); e=a[:,1]**2+a[:,2]**2; K=a[:,4]; m=K*np.sqrt(1-e*e)/28.4329*(P/365.25)**(1/3)*M**(2/3); ax=(M*(P/365.25)**2)**(1/3); print('  P %.2f (%.2f to %.2f)'%tuple(np.percentile(P,[50,16,84])),'| K',q(K),'| e',q(e),'| msini MJ',q(m),'| a',q(ax),'| T0 %.0f K'%(278.5*L**.25/np.median(ax)**.5)); print('    e 95%% below %.2f'%np.percentile(e,95))
    d=np.arange(Time('2027-01-15').mjd+.5,Time('2027-05-20').mjd,1.); D=C[rng.choice(len(C),1500)]; Y=sum(np.array([hs.kepl(d,*c[5*j:5*j+4])[:,0]*c[5*j+4] for c in D]) for j in range(N)); best=[]
    for i in range(0,len(d),2):
        for k in range(i+5,len(d),2): x=Y[:,k]-Y[:,i]; best.append((abs(np.median(x))-1.3*x.std(),i,k))
    best.sort(reverse=True); _,i,k=best[0]; x=Y[:,k]-Y[:,i]; print('  best contrast: %s to %s change %.0f (%.0f to %.0f; 95%% %.0f to %.0f) m/s'%(Time(d[i],format='mjd').iso[:10],Time(d[k],format='mjd').iso[:10],*np.percentile(x,[50,16,84,2.5,97.5])))
    for i in range(0,len(d),12): print('    ',Time(d[i],format='mjd').iso[:10],'%.0f (%.0f to %.0f)'%tuple(np.percentile(Y[:,i],[50,16,84])),end=';')
    print()
