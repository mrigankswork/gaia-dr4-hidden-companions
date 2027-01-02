# final numbers: pool seeds, give 68 and 95 % ranges; minimum masses; spread between set-ups
import sys; sys.path.insert(0,'.'); import numpy as np,glob
D=2*np.pi; GM=1.32712440018e20; MJ=1/1047.5655; AU=1.495978707e11
def el(c,nc,k): q=c[:,7*k:7*k+7]; M=c[:,7*nc]; P=np.exp(q[:,0]); e=q[:,1]**2+q[:,2]**2; m=np.exp(q[:,4]); a=((P*86400)**2*GM*(M+m*MJ)/(4*np.pi**2))**(1/3)/AU; i=np.degrees(np.arccos(q[:,5])); si=np.sqrt(1-q[:,5]**2); K=D*a*AU*m*MJ/(M+m*MJ)*si/(P*86400*np.sqrt(1-e*e)); return dict(P=P,e=e,m=m,msini=m*si,a=a,i=i,K=K)
def sh(lab,files,nc):
    c=np.concatenate([np.load(f)['c'] for f in files])
    for k in range(nc):
        E=el(c,nc,k); print(lab,'bc'[k] if nc>1 else 'b',' | '.join('%s %.4g +%.2g -%.2g (%.4g-%.4g)'%(x,*(lambda p:(p[2],p[3]-p[2],p[2]-p[1],p[0],p[4]))(np.percentile(v,[2.5,15.87,50,84.13,97.5]))) for x,v in E.items()))
j='exo/out/j_'
sh('HD 823 all',[j+'HD823_all_1.npz',j+'HD823_all_2.npz'],1); sh('HD 823 tied zero points',[j+'HD823_zp_1.npz'],1); sh('HD 823 no Hipparcos',[j+'HD823_nohip_1.npz'],1); sh('HD 823 positions only',[j+'HD823_norv_1.npz'],1)
sh('HD 24045 all',[j+'HD24045_all_1.npz',j+'HD24045_all_2.npz'],1); sh('HD 24045 tied',[j+'HD24045_zpB_1.npz'],1); sh('HD 24045 positions only',[j+'HD24045_norv_1.npz'],1)
sh('HD 136257 tied',[j+'HD136257c_zpB_1.npz',j+'HD136257c_zpB_2.npz'],2); sh('HD 136257 free',[j+'HD136257c_twoB_1.npz'],2); sh('HD 136257 positions only',[j+'HD136257c_norv_1.npz'],1)
