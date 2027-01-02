import numpy as np; from astropy.time import Time
B='../astra/beehive/'; src=open(B+'fitrv.py').read(); m=src[src.index('def model'):src.index('def getfit')]; exec(m)
d=np.arange(Time('2027-02-01').mjd+.5,Time('2027-05-31').mjd+1,1.); two=np.array([Time('2027-02-22').mjd,Time('2027-04-24').mjd]); rng=np.random.default_rng(1)
import glob
for f in ['post1960.npy','post1961.npy']+[x[len(B):] for x in sorted(glob.glob(B+'fc*.npy'))]:
    z=np.load(B+f); 
    if z.ndim!=2 or z.shape[1] not in (10,11): print(f,z.shape); continue
    if z.shape[1]==10: z=np.c_[np.zeros(len(z)),z]
    z=z[rng.choice(len(z),min(1500,len(z)),replace=False)].copy(); z[:,0]=0; y=model(d,z); s=np.ptp(y,axis=1); q=model(two,z); q=q[:,1]-q[:,0]
    print('%-18s swing %.0f (68%% %.0f-%.0f; 95%% %.0f-%.0f) change Feb-Apr %.0f (%.0f-%.0f; 95%% %.0f-%.0f) P_b %.3f'%(f,*np.percentile(s,[50,16,84,2.5,97.5]),*np.percentile(q,[50,16,84,2.5,97.5]),np.median(z[:,1])))
