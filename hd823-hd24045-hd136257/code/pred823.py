import sys; sys.argv=[sys.argv[0]]+sys.argv[1:]; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); import numpy as np,pandas as pd; from rvmc import *
d=pd.read_csv('exo/out/HD823.csv'); F=RV(d); c=np.concatenate([np.load(f'exo/out/rvmc_HD823_C98,C07,C14,C24_{s}.npz')['c'][::20] for s in(1,2,3)]); n2=np.load('exo/out/rvmc_HD823_C07,C14,C24_1.npz')['c'][::10]; n1=np.load('exo/out/rvmc_HD823_C14_1.npz')['c'][::10]
H=pd.read_csv('../hunt4/htar_HD823.csv',usecols=['t']).t.values+.5; N=pd.read_csv('exo/rv/NIRPS_2319816363189763456.csv',usecols=['mjd']).mjd.values+.5
def show(c,t,l):
    y=F.curve(c,np.array(t)-T0); dy=y[:,-1]-y[:,0]; sl=np.array([np.polyfit((np.array(t)-np.mean(t))/365.25,r,1)[0] for r in y]); print(l,'slope m/s/yr %.2f (95%% %.2f to %.2f)'%(np.median(sl),*np.percentile(sl,[2.5,97.5]))); return y,sl
if __name__=='__main__':
    for nm,x in(('HARPS',np.sort(H)),('NIRPS',np.sort(N))):
        print(nm,len(x),'nights MJD %.0f-%.0f'%(x[0]-.5,x[-1]-.5))
        for l,k in(('  all CORALIE',c),('  without 1998-2007',n2),('  2014-2024 only',n1)): show(k,x,l)
